"""Generate an HTML report summarizing NCI Pollination results.

InVEST calls ``report`` after a model run because it is named in ``MODEL_SPEC.reporter``.
The other functions are shared with models that extend this one.
"""

import logging
import os
import time

import numpy as np
import pandas as pd
import pygeoprocessing
from natcap.invest import __version__, gettext
from natcap.invest.reports import jinja_env, raster_utils, report_constants
from natcap.invest.reports.raster_utils import RasterDatatype, RasterPlotConfig

LOGGER = logging.getLogger(__name__)

# Extends the base template used by InVEST's own reports
TEMPLATE = jinja_env.from_string("""
{% extends 'base.html' %}

{% block styles %}
  {{ super() }}
  {% include 'datatable-styles.html' %}
{% endblock styles %}

{% block content %}
  {{ super() }}

  {% from 'args-table.html' import args_table %}
  {% from 'caption.html' import caption %}
  {% from 'content-grid.html' import content_grid %}
  {% from 'metadata.html' import list_metadata %}
  {% from 'raster-plot-img.html' import raster_plot_img %}
  {% from 'wide-table.html' import wide_table %}

  <h2 class="section-header">Results</h2>
  {% for section in sections %}
    {% set items = [] %}
    {% if section.note %}
      {% set _ = items.append((caption(section.note, pre_caption=True), 100)) %}
    {% endif %}
    {% if section.table %}
      {% set _ = items.append((wide_table(section.table | safe, font_size_px=16), 100)) %}
    {% endif %}
    {% if section.img_src %}
      {% set _ = items.append((raster_plot_img(section.img_src, section.heading), 100)) %}
    {% endif %}
    {% if section.caption %}
      {% set _ = items.append((caption(section.caption, definition_list=True), 100)) %}
    {% endif %}
    {{ accordion_section(section.heading, content_grid(items), expanded=section.expanded) }}
  {% endfor %}

  {{ accordion_section(
    'Output Raster Stats',
    content_grid([
      (stats_table_note, 100),
      (wide_table(output_raster_stats_table | safe, font_size_px=16), 100)
    ]),
    expanded=False
  )}}

  <h2 class="section-header">Inputs</h2>
  {{ accordion_section('Arguments', args_table(args_dict)) }}
  {{ accordion_section(
    'Land Use/Land Cover Inputs',
    content_grid([
      (caption(raster_group_caption, pre_caption=True), 100),
      (raster_plot_img(lulc_img_src, 'LULC Inputs'), 100),
      (wide_table(lulc_legend_html | safe), 100),
      (caption(lulc_caption, definition_list=True), 100)
    ])
  )}}
  {{ accordion_section(
    'Input Raster Stats',
    content_grid([
      (stats_table_note, 100),
      (wide_table(input_raster_stats_table | safe, font_size_px=16), 100)
    ])
  )}}

  <h2 class="section-header">Metadata</h2>
  {{ accordion_section(
    'Output Filenames and Descriptions',
    list_metadata(model_spec_outputs),
    expanded=False
  )}}
{% endblock content %}

{% block scripts %}
  {{ super() }}
  {% include 'datatable-js.html' %}
{% endblock scripts %}
""")


def make_section(
    heading, img_src=None, caption=None, table=None, note=None, expanded=True
) -> dict:
    """Define a collapsible section of the report's results."""
    return {
        "heading": heading,
        "img_src": img_src,
        "caption": caption,
        "table": table,
        "note": note,
        "expanded": expanded,
    }


def raster_section(
    heading, output_ids, file_registry, model_spec, keys=(), divergent=False, **kwargs
) -> dict | None:
    """Create a section that maps one or more continuous outputs.

    Args:
        heading (str): section heading.
        output_ids (list): ids of the outputs to plot. Outputs that weren't created are
            skipped. If an output has one file per species, all of them are plotted.
        file_registry (dict): registry returned by the model's ``execute`` function.
        model_spec (ModelSpec): the model's ``MODEL_SPEC``.
        keys (tuple): values of any fields that come before species in the id.
        divergent (bool): whether values are centered on zero, such as a change.
        kwargs: passed to ``make_section``.

    Returns:
        dict: the section, or None if none of the outputs were created.
    """
    configs = []
    for output_id in output_ids:
        entry = file_registry.get(output_id, {})
        for key in keys:
            entry = entry.get(key, {})
        paths = entry.values() if isinstance(entry, dict) else [entry]
        configs.extend(
            RasterPlotConfig(
                raster_path=path,
                datatype=(
                    RasterDatatype.divergent
                    if divergent
                    else RasterDatatype.continuous
                ),
                spec=model_spec.get_output(output_id),
            )
            for path in paths
        )
    if not configs:
        return None

    kwargs.setdefault("note", report_constants.RASTER_GROUP_CAPTION)
    return make_section(
        heading,
        img_src=raster_utils.plot_and_base64_encode_rasters(configs),
        caption=raster_utils.caption_raster_list(configs),
        **kwargs,
    )


def raster_summary(raster_path: str) -> tuple[float, float]:
    """Calculate the mean and maximum of a raster's valid pixels."""
    nodata = pygeoprocessing.get_raster_info(raster_path)["nodata"][0]
    total, count, maximum = 0.0, 0, -np.inf
    for _, block in pygeoprocessing.iterblocks((raster_path, 1)):
        valid = block[~pygeoprocessing.array_equals_nodata(block, nodata)]
        if valid.size:
            total += valid.sum(dtype=np.float64)
            count += valid.size
            maximum = max(maximum, float(valid.max()))
    return (total / count, maximum) if count else (np.nan, np.nan)


def species_means_table(columns: dict) -> str:
    """Create an HTML table of mean raster values, with one row per species.

    Args:
        columns (dict): maps column names to dictionaries of species to raster paths.
            Empty columns are skipped.
    """
    table = pd.DataFrame(
        {
            column: {species: raster_summary(path)[0] for species, path in paths.items()}
            for column, paths in columns.items()
            if paths
        }
    )
    return table.to_html(na_rep="")


def pollination_sections(file_registry: dict, model_spec) -> list:
    """Create the sections that describe pollinator supply, crop yield, and scenarios."""
    sections = [
        make_section(
            gettext("Results by Species"),
            table=species_means_table(
                {
                    gettext("Mean pollinator supply"): file_registry.get(
                        "pollinator_supply_[SPECIES]"
                    ),
                    gettext("Mean change in pollinator supply"): file_registry.get(
                        "d_pollinator_supply_[SPECIES]"
                    ),
                }
            ),
            note=gettext("Values are averaged across all valid pixels."),
        ),
        raster_section(
            gettext("Pollinator Supply and Visitation"),
            ["pollinator_supply_index", "pollinator_visitation_index"],
            file_registry,
            model_spec,
        ),
        raster_section(
            gettext("Pollinator Supply by Species"),
            ["pollinator_supply_[SPECIES]"],
            file_registry,
            model_spec,
            expanded=False,
        ),
        raster_section(
            gettext("Crop Yield"),
            ["annual_crop_yield_value", "attributed_annual_crop_yield_value"],
            file_registry,
            model_spec,
        ),
        raster_section(
            gettext("Scenario: Change from Baseline"),
            ["d_pollinator_supply_index", "d_annual_crop_yield_value"],
            file_registry,
            model_spec,
            divergent=True,
        ),
        raster_section(
            gettext("Scenario: Change in Pollinator Supply by Species"),
            ["d_pollinator_supply_[SPECIES]"],
            file_registry,
            model_spec,
            divergent=True,
            expanded=False,
        ),
    ]
    return [section for section in sections if section]


def write_report(
    sections: list,
    file_registry: dict,
    args_dict: dict,
    model_spec,
    target_html_filepath: str,
) -> None:
    """Render results sections, along with a standard summary of inputs, to HTML."""
    lulc_ids = ["landcover_raster_path"]
    if args_dict["scenario_analysis"]:
        lulc_ids.append("scenario_landcover_raster_path")
    lulc_paths = [args_dict[lulc_id] for lulc_id in lulc_ids]
    lulc_img_src, lulc_legend_html = raster_utils.plot_categorical_raster_with_table(
        lulc_paths
    )

    html = TEMPLATE.render(
        report_script=model_spec.reporter,
        invest_version=__version__,
        report_filepath=target_html_filepath,
        model_id=model_spec.model_id,
        model_name=model_spec.model_title,
        model_description=model_spec.about,
        userguide_page=model_spec.userguide,
        timestamp=time.strftime("%Y-%m-%d %H:%M"),
        args_dict=args_dict,
        sections=sections,
        lulc_img_src=lulc_img_src,
        lulc_legend_html=lulc_legend_html,
        lulc_caption=[
            f"{os.path.basename(path)}:{model_spec.get_input(lulc_id).about}"
            for lulc_id, path in zip(lulc_ids, lulc_paths)
        ],
        raster_group_caption=report_constants.RASTER_GROUP_CAPTION,
        stats_table_note=report_constants.STATS_TABLE_NOTE,
        output_raster_stats_table=raster_utils.raster_workspace_summary(
            file_registry
        ).to_html(na_rep=""),
        input_raster_stats_table=raster_utils.raster_inputs_summary(
            args_dict, model_spec
        ).to_html(na_rep=""),
        model_spec_outputs=model_spec.outputs,
    )
    with open(target_html_filepath, "w", encoding="utf-8") as target_file:
        target_file.write(html)
    LOGGER.info(f"Created {target_html_filepath}")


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
    write_report(
        pollination_sections(file_registry, model_spec),
        file_registry,
        args_dict,
        model_spec,
        target_html_filepath,
    )
