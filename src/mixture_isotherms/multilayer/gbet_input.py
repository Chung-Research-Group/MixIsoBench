"""Match a supplied gBET parameter set and vapor–liquid dew state to a gas mixture."""

import json
import math

def read_conditions(path, labels):
    if path is None:
        return {}
    from .gbet import monolayer_model

    data = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict) or not isinstance(data.get("components"), list) or len(data["components"]) != 2:
        raise ValueError("gBET input requires two ordered component labels.")
    if not isinstance(data.get("material"), str) or not data["material"].strip():
        raise ValueError("gBET input requires a material label.")
    if any(not isinstance(name, str) or not name.strip() for name in data["components"]) or len(set(data["components"])) != 2:
        raise ValueError("gBET component labels must be distinct nonempty strings.")
    for field, expected in zip(("material", "component_1", "component_2"),
                               (data["material"], *data["components"])):
        if labels.get(field) and labels[field] != expected:
            raise ValueError(f"gBET {field} does not match the pure-component isotherms.")
        labels[field] = expected
    if not isinstance(data.get("isotherms"), list) or not data["isotherms"]:
        raise ValueError("gBET input requires temperature-specific isotherms.")
    tables = {}
    for item in data["isotherms"]:
        if not isinstance(item, dict) or not isinstance(item.get("parameters"), dict) or not isinstance(item.get("dew_points"), list):
            raise ValueError("Each gBET isotherm needs T_K, parameters and a dew_points list.")
        monolayer_model(item["parameters"])
        temp = item.get("T_K")
        if not isinstance(temp, (float, int)) or not math.isfinite(temp) or temp <= 0 or any(abs(temp-t)<=1e-5 for t in tables):
            raise ValueError("gBET temperatures must be unique, positive and finite.")
        points = {}
        for state in item["dew_points"]:
            if not isinstance(state, dict) or not {"y1", "dew_pressure_bar", "liquid_mole_fractions", "eta"} <= state.keys():
                raise ValueError("Each gBET dew point needs y1, dew_pressure_bar, liquid_mole_fractions and eta.")
            y = state["y1"]
            if not isinstance(y, (int, float)) or not math.isfinite(y) or not 0 <= y <= 1 or any(abs(y-v)<=1e-7 for v in points):
                raise ValueError("gBET dew points need distinct gas mole fractions in [0,1] at each temperature.")
            points[y] = state
        tables[temp] = (item["parameters"], points)
    return tables
