"""Material-, component- and temperature-specific inputs for literature models."""
import math

ZEOLITE = frozenset({"Nitta_heterogeneous", "Ruthven_cage", "Ustinov_cavity"})
WILKINS = "Wilkins_selected"
REQUIRED = ZEOLITE | {"MSAM_Jensen"}
SUPPORTED = REQUIRED | {WILKINS}


def parse(data, labels, tolerance):
    if not isinstance(data, dict) or not isinstance(data.get("material"), str) or not data["material"].strip():
        raise ValueError("Model inputs need a material name matching the pure-component data.")
    if labels.get("material") != data["material"]:
        raise ValueError("Model-input material must match the pure-component isotherm material.")
    components = [labels.get("component_1"), labels.get("component_2")]
    if not all(components) or data.get("components") != components:
        raise ValueError("Model-input components must match the named pure gases in order.")
    entries = data.get("conditions")
    if not isinstance(entries, list) or not entries:
        raise ValueError("Model inputs require a nonempty conditions list.")
    result = {}
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError("Each model-input condition must be an object.")
        key, temp, parameters = (entry.get(k) for k in ("workflow", "T_K", "parameters"))
        if not isinstance(key, str) or key not in SUPPORTED:
            raise ValueError(f"Unknown supplied-input workflow: {key!r}")
        if isinstance(temp, bool) or not isinstance(temp, (int, float)) or not math.isfinite(temp) or temp <= 0:
            raise ValueError("Model-input T_K must be finite and positive.")
        if not isinstance(parameters, dict) or not parameters:
            raise ValueError(f"{key}: parameters must be a nonempty object.")
        if key == WILKINS:
            from ..multilayer.wilkins import input_record

            parameters = input_record(parameters)
            records = parameters.get("components")
            if (not isinstance(records, list) or len(records) != 2 or
                    any(not isinstance(record, dict) for record in records) or
                    [record.get("name") for record in records] != components):
                raise ValueError("Wilkins component names and order must match the two pure-component isotherms.")
        if "temperature_K" in parameters:
            raise ValueError("Supply the condition temperature in T_K only.")
        bucket = result.setdefault(key, {})
        if any(abs(existing-temp) <= 2*tolerance for existing in bucket):
            raise ValueError(f"{key}: repeated or indistinguishable temperatures near {temp:g} K.")
        bucket[temp] = dict(parameters)
    return result
