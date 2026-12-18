"""Generate an HTML report summarizing pesticide risk to pollinators.

InVEST calls ``report`` after a model run because it is named in ``MODEL_SPEC.reporter``.
"""

import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pygeoprocessing
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from natcap.invest import gettext
from natcap.invest.reports import raster_utils, report_constants
from osgeo import gdal

from .nci_pollination import reporter as pollination_reporter

_MAX_PLOT_PIXELS = 800  # maximum width or height to read for each categorical map


def _read_categories(raster_path: str) -> dict:
    """Read the labels and colors that the model embeds in categorical rasters.

    Returns:
        dict: maps pixel values to tuples of (label, RGB color with values from 0 to 1).
    """
    raster = gdal.OpenEx(raster_path, gdal.OF_RASTER)
    band = raster.GetRasterBand(1)
    table, colors = band.GetDefaultRAT(), band.GetRasterColorTable()
    categories = {}
    for row in range(table.GetRowCount()):
        value = table.GetValueAsInt(row, 0)
        color = tuple(c / 255 for c in colors.GetColorEntry(value)[:3])
        categories[value] = (table.GetValueAsString(row, 1), color)
    band = raster = None
    return dict(sorted(categories.items()))


def _plot_categorical_rasters(raster_paths: dict, categories: dict) -> str:
    """Map categorical rasters using the model's own colors and a shared legend.

    Args:
        raster_paths (dict): maps plot titles to raster paths.
        categories (dict): categories from ``_read_categories``.

    Returns:
        str: base64-encoded PNG.
    """
    values = list(categories)
    colormap = ListedColormap([color for _, color in categories.values()])
    norm = BoundaryNorm([*values, values[-1] + 1], colormap.N)

    n_cols = min(3, len(raster_paths))
    n_rows = math.ceil(len(raster_paths) / n_cols)
    figure, axes = plt.subplots(
        n_rows, n_cols, figsize=(12, 4 * n_rows), layout="constrained", squeeze=False
    )
    for axis in axes.flat:
        axis.set_axis_off()
    for axis, (title, path) in zip(axes.flat, raster_paths.items()):
        raster = gdal.OpenEx(path, gdal.OF_RASTER)
        scale = min(1, _MAX_PLOT_PIXELS / max(raster.RasterXSize, raster.RasterYSize))
        array = raster.GetRasterBand(1).ReadAsArray(
            buf_xsize=max(1, int(raster.RasterXSize * scale)),
            buf_ysize=max(1, int(raster.RasterYSize * scale)),
        )
        raster = None
        masked = np.ma.masked_where(~np.isin(array, values), array)
        axis.imshow(masked, cmap=colormap, norm=norm, interpolation="none")
        axis.set_title(title, loc="left")
    figure.legend(
        handles=[
            Patch(facecolor=color, edgecolor="gray", label=label)
            for label, color in categories.values()
        ],
        loc="outside lower center",
        ncols=3,
    )
    plt.close(figure)
    return raster_utils.base64_encode(figure)


def _category_percent_table(raster_paths: dict, categories: dict) -> str:
    """Create an HTML table of the percent of valid area in each category."""
    columns = {}
    for title, path in raster_paths.items():
        counts = dict.fromkeys(categories, 0)
        for _, block in pygeoprocessing.iterblocks((path, 1)):
            for value, count in zip(*np.unique(block, return_counts=True)):
                if value in counts:
                    counts[value] += int(count)
        total = sum(counts.values())
        columns[title] = {
            label: round(100 * counts[value] / total, 1) if total else np.nan
            for value, (label, _) in categories.items()
        }
    return pd.DataFrame(columns).to_html(na_rep="")


def _categorical_section(
    heading: str, output_id: str, raster_paths: dict, model_spec, **kwargs
) -> dict | None:
    """Create a section with categorical maps and the percent of area by category."""
    if not raster_paths:
        return None
    categories = _read_categories(next(iter(raster_paths.values())))
    return pollination_reporter.make_section(
        heading,
        img_src=_plot_categorical_rasters(raster_paths, categories),
        table=_category_percent_table(raster_paths, categories),
        note=[
            model_spec.get_output(output_id).about,
            gettext("The table shows the percent of valid area in each category."),
        ],
        **kwargs,
    )


def _hazard_table(hazard_paths: dict) -> str:
    """Create an HTML table summarizing pesticide hazard for each species."""
    rows = {}
    for species, path in hazard_paths.items():
        mean, maximum = pollination_reporter.raster_summary(path)
        rows[species] = {
            gettext("Mean hazard"): mean,
            gettext("Maximum hazard"): maximum,
        }
    return pd.DataFrame.from_dict(rows, orient="index").to_html(na_rep="")


def pesticide_sections(file_registry: dict, args_dict: dict, model_spec) -> list:
    """Create the sections that describe pesticide risk and landscape decisions."""
    if not args_dict["pesticide_analysis"]:
        return []

    pesticide = args_dict["pesticide_name"]
    hazard_id = "pesticide_hazard_[PESTICIDE]_[SPECIES]"
    sections = [
        pollination_reporter.raster_section(
            gettext("Pesticide Application Rate"),
            ["pesticide_application_rate_[PESTICIDE]"],
            file_registry,
            model_spec,
        ),
        pollination_reporter.raster_section(
            gettext("Pesticide Hazard by Species"),
            [hazard_id],
            file_registry,
            model_spec,
            keys=(pesticide,),
            table=_hazard_table(file_registry.get(hazard_id, {}).get(pesticide, {})),
            note=[
                gettext(
                    "Hazard is pesticide exposure divided by the species' toxicity"
                    " threshold, so values above 1 exceed the threshold."
                ),
                report_constants.RASTER_GROUP_CAPTION,
            ],
        ),
    ]

    if args_dict["landscape_decision_analysis"]:
        for heading, output_id, has_pesticide, expanded in [
            (
                gettext("Recommended Actions"),
                "decision_matrix_[PESTICIDE]_[SPECIES]",
                True,
                True,
            ),
            (gettext("Habitat Quality"), "habitat_quality_[SPECIES]", False, False),
            (
                gettext("Restoration Potential"),
                "marginal_pollinator_value_[SPECIES]",
                False,
                False,
            ),
            (
                gettext("Pesticide Toxicity"),
                "pesticide_toxicity_[PESTICIDE]_[SPECIES]",
                True,
                False,
            ),
        ]:
            paths = file_registry.get(output_id, {})
            if has_pesticide:
                paths = paths.get(pesticide, {})
            sections.append(
                _categorical_section(
                    heading, output_id, paths, model_spec, expanded=expanded
                )
            )
    return [section for section in sections if section]


def report(
    file_registry: dict, args_dict: dict, model_spec, target_html_filepath: str
) -> None:
    """Generate an HTML summary of model results.

    Args:
        file_registry (dict): the registry returned by the model's ``execute`` function.
        args_dict (dict): the arguments passed to the model's ``execute`` function.
        model_spec (ModelSpec): the model's ``MODEL_SPEC``.
        target_html_filepath (str): path to the HTML file to create.
    """
    pollination_reporter.write_report(
        pollination_reporter.pollination_sections(file_registry, model_spec)
        + pesticide_sections(file_registry, args_dict, model_spec),
        file_registry,
        args_dict,
        model_spec,
        target_html_filepath,
    )
