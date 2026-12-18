"""Build the file registry that InVEST expects ``execute`` to return."""

import itertools
import os
import re

from natcap.invest import utils


def build_registry(
    outputs: list,
    args: dict,
    file_registry,
    scenario_file_registry,
    field_values: dict,
) -> dict:
    """Map output ids to the paths of the files created by a model run.

    ``FileRegistry.registry`` can't be used directly because it only keeps the last
    value of the second field for ids with multiple fields (e.g.,
    ``[PESTICIDE]_[SPECIES]``), and because baseline and scenario outputs are tracked
    in separate registries.

    Scenario versions of baseline outputs (e.g., the scenario's
    ``habitat_nesting_index_[SPECIES]``) share an id with the baseline file, so only
    the baseline file is included.

    Args:
        outputs (list): the ``outputs`` of the model's ``MODEL_SPEC``.
        args (dict): preprocessed model arguments.
        file_registry (FileRegistry): registry for baseline outputs.
        scenario_file_registry (FileRegistry): registry for scenario outputs, or None
            if scenario analysis was not run.
        field_values (dict): maps field names (e.g., "SPECIES") to lists of values.

    Returns:
        dict: nested dictionary of output ids to absolute paths, in the same format as
            ``FileRegistry.registry``. Only includes files that exist.
    """
    registry = {}
    for output in outputs:
        created_if = str(output.created_if)
        if not utils.evaluate_expression(created_if, args):
            continue  # ignore files left over from previous runs

        source = file_registry
        if "scenario_analysis" in created_if:
            source = scenario_file_registry

        fields = re.findall(r"\[(\w+)\]", output.id)
        for values in itertools.product(*[field_values.get(f, []) for f in fields]):
            path = source[(output.id, *values)]
            if not os.path.exists(path):
                continue
            entry = registry
            keys = [output.id, *[str(value) for value in values]]
            for key in keys[:-1]:
                entry = entry.setdefault(key, {})
            entry[keys[-1]] = path

    return registry
