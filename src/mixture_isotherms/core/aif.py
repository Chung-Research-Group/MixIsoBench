"""Read Adsorption Information Files (AIF) and write MixIsoBench tables.

The data names are those of version 1.0.0 of the AIF dictionary
(https://github.com/AIF-development-team/adsorptioninformationformat; Evans, Bon,
Senkovska and Kaskel, Langmuir 2021, 37, 4222). The reader also accepts the names
``_exptl_adsorptive``, ``_units_loading`` and ``_sample_material_id`` of earlier files.

MixIsoBench uses fugacity in bar and absolute loading in mol/kg. The reader uses the
adsorption branch of a file. It does not use the desorption branch.
"""

import csv
import io
import math
import re

PURE_FIELDS = ["material", "component", "T_K", "f_bar", "q_mol_kg"]
STATE_FIELDS = ["material", "component_1", "component_2", "state_id", "T_K", "P_bar_abs", "y1",
                "q1_ref_mol_kg", "q2_ref_mol_kg"]

# Pressure units in bar.
_PRESSURE = {
    "pa": 1e-5, "hpa": 1e-3, "kpa": 1e-2, "kilopa": 1e-2, "mpa": 10.0, "megpa": 10.0, "megapa": 10.0,
    "bar": 1.0, "mbar": 1e-3, "millibar": 1e-3, "atm": 1.01325, "torr": 1.01325 / 760, "mmhg": 1.01325 / 760,
    "psi": 0.0689475729,
}
# Loading units in mol/kg. One cm3 of gas at 273.15 K and 101.325 kPa (STP) is 1/22414 mol.
_STP_CM3_PER_MMOL = 22.414
_LOADING = {
    "mol/kg": 1.0, "mmol/g": 1.0, "mol-per-kilogm": 1.0, "millimol-per-gm": 1.0, "mol/g": 1e3, "mol-per-gm": 1e3,
    "mmol/kg": 1e-3, "umol/g": 1e-3, "micromol-per-gm": 1e-3,
    **dict.fromkeys(("cm3(stp)/g", "cm3stp/g", "cm3/gstp", "cm3/g(stp)", "cc(stp)/g", "ccstp/g", "cc/gstp",
                     "ml(stp)/g", "mlstp/g", "ml/gstp", "cm3/g", "cc/g", "ml/g"), 1.0 / _STP_CM3_PER_MMOL),
}
# Mass units of the adsorptive in a loading unit, in g of adsorptive for each g of adsorbent.
_MASS_LOADING = {"mg/g": 1e-3, "g/g": 1.0, "g/kg": 1e-3, "kg/kg": 1.0}
# Standard atomic weights (IUPAC, abridged) for the molar mass of an adsorptive, in g/mol.
_ATOMS = {"H": 1.008, "He": 4.0026, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Ne": 20.180,
          "S": 32.06, "Cl": 35.45, "Ar": 39.95, "Kr": 83.798, "Xe": 131.29}
_FORMULAS = {
    "carbon dioxide": "CO2", "nitrogen": "N2", "methane": "CH4", "water": "H2O", "water vapor": "H2O",
    "water vapour": "H2O", "hydrogen": "H2", "oxygen": "O2", "argon": "Ar", "helium": "He", "krypton": "Kr",
    "xenon": "Xe", "carbon monoxide": "CO", "ethane": "C2H6", "ethylene": "C2H4", "ethene": "C2H4",
    "propane": "C3H8", "propylene": "C3H6", "propene": "C3H6", "sulfur dioxide": "SO2", "ammonia": "NH3",
    "hydrogen sulfide": "H2S", "n-butane": "C4H10", "butane": "C4H10",
}
_TOKEN = re.compile(r"""'((?:[^']|'(?=\S))*)'|"((?:[^"]|"(?=\S))*)"|(\S+)""")


def is_aif(text):
    """True if the text has the layout of an AIF: a data block with adsorption data names."""
    return bool(re.search(r"^\s*data_", text, re.M | re.I)) and "_adsorp_" in text


def _tokens(line):
    found = []
    for match in _TOKEN.finditer(line):
        if match.group(3) is not None and match.group(3).startswith("#"):
            break
        found.append(next(group for group in match.groups() if group is not None))
    return found


def parse(text):
    """Data blocks of an AIF text: a list of (items, loops).

    ``items`` maps each data name to its text value. ``loops`` is a list of tables, each of
    which maps a data name to the list of its text values.
    """
    blocks = []
    items = loops = loop = pending = None
    header = in_text = False

    def block():
        nonlocal items, loops
        items, loops = {}, []
        blocks.append((items, loops))

    for number, raw in enumerate(text.splitlines(), 1):
        if raw.startswith(";"):                      # a text field between two lines that start with ";"
            in_text = not in_text
            continue
        if in_text:
            continue
        tokens = _tokens(raw)
        if not tokens:
            continue
        head = tokens[0]
        if head.lower().startswith("data_"):
            block()
            loop = pending = None
            continue
        if items is None:
            block()
        if head.lower() == "loop_":
            loop = {"names": [], "values": []}
            loops.append(loop)
            header, pending, tokens = True, None, tokens[1:]
            if not tokens:
                continue
            head = tokens[0]
        if head.startswith("_"):
            if loop is not None and header:
                loop["names"] += tokens
                continue
            loop = None
            if len(tokens) > 1:
                items[head] = " ".join(tokens[1:])
                pending = None
            else:
                pending = head
        elif loop is not None:
            header = False
            # One line holds full rows. A different count is a damaged table, and its numbers would move to wrong columns.
            if len(tokens) % len(loop["names"]):
                raise ValueError(f"AIF line {number}: {len(tokens)} values for {len(loop['names'])} columns "
                                 f"({', '.join(loop['names'])})")
            loop["values"] += tokens
        elif pending is not None:
            items[pending] = " ".join(tokens)
            pending = None
        else:
            raise ValueError(f"AIF line {number}: a value without a data name")
    tables = []
    for items, loops in blocks:
        columns = []
        for loop in loops:
            names, values = loop["names"], loop["values"]
            if not names:
                raise ValueError("AIF: a loop without data names")
            columns.append({name: values[k::len(names)] for k, name in enumerate(names)})
        tables.append((items, columns))
    return tables


def _unit(value):
    text = (value or "").strip().lower()
    for old, new in (("³", "3"), ("µ", "u"), ("μ", "u"), (" ", ""), ("^", ""), ("_", "")):
        text = text.replace(old, new)
    return text


def _number(text, name):
    try:
        value = float(text)
    except (TypeError, ValueError):
        raise ValueError(f"AIF: {name} is not a number ({text!r})") from None
    if not math.isfinite(value):
        raise ValueError(f"AIF: {name} is not finite")
    return value


def molar_mass(formula):
    """Molar mass in g/mol of a formula such as CO2, or None if the formula has an element that the reader has not."""
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", formula or "")
    if not parts or "".join(a + n for a, n in parts) != formula or any(a not in _ATOMS for a, _ in parts):
        return None
    return sum(_ATOMS[a] * int(n or 1) for a, n in parts)


def _component(*names):
    """A short label for an adsorptive: its formula if the name is known, otherwise the name as given."""
    for name in names:
        text = (name or "").strip()
        if not text:
            continue
        if text.lower() in _FORMULAS:
            return _FORMULAS[text.lower()]
        return text
    return ""


def _pressure_factor(items):
    unit = _unit(items.get("_units_pressure"))
    if unit not in _PRESSURE:
        raise ValueError(f"AIF: pressure unit {items.get('_units_pressure')!r} is not known. "
                         f"Use one of {', '.join(sorted(_PRESSURE))}")
    return _PRESSURE[unit], items["_units_pressure"]


def _loading_factor(items, component):
    given = items.get("_units_sorbed_amount") or items.get("_units_loading")
    unit = _unit(given)
    if unit in _LOADING:
        return _LOADING[unit], given
    if unit in _MASS_LOADING:
        mass = items.get("_adsorptive_molecular_weight")
        mass = _number(mass, "_adsorptive_molecular_weight") if mass else molar_mass(
            _component(items.get("_adsorptive_formula"), component))
        if not mass:
            raise ValueError(f"AIF: the loading unit {given!r} needs the molar mass of {component or 'the adsorptive'}. "
                             "Give _adsorptive_formula, or give the loading in mmol/g")
        return 1e3 * _MASS_LOADING[unit] / mass, given
    raise ValueError(f"AIF: loading unit {given!r} is not known. Use mol/kg, mmol/g, cm3(STP)/g, mg/g or g/g")


def _temperature(items):
    value = _number(items.get("_exptl_temperature"), "_exptl_temperature")
    unit = _unit(items.get("_units_temperature") or "K")
    if unit in ("k", "kelvin"):
        return value
    if unit in ("c", "°c", "degc", "celsius"):
        return value + 273.15
    raise ValueError(f"AIF: temperature unit {items.get('_units_temperature')!r} is not known. Use K or °C")


def _material(items):
    return (items.get("_adsnt_material_name") or items.get("_sample_material_id") or "").strip()


def _column(loops, *names):
    for name in names:
        for loop in loops:
            if name in loop:
                return name, loop[name], loop
    return None, None, None


def isotherms(text):
    """Pure-component isotherms of an AIF text, one for each data block that has an adsorption loop.

    Each isotherm is a dict with material, component, T_K, f_bar, q_mol_kg and notes.
    """
    found = []
    for items, loops in parse(text):
        amount_name, amounts, loop = _column(loops, "_adsorp_amount_absolute", "_adsorp_amount", "_adsorp_amount_excess",
                                             "_adsorp_amount_net")
        if amounts is None:
            continue
        pressure_name = "_adsorp_fugacity" if "_adsorp_fugacity" in loop else "_adsorp_pressure"
        if pressure_name not in loop:
            raise ValueError("AIF: the adsorption loop has no _adsorp_pressure")
        component = _component(items.get("_adsorptive_formula"), items.get("_adsorptive_name"),
                               items.get("_exptl_adsorptive"), items.get("_adsorptive_info"))
        p_factor, p_unit = _pressure_factor(items)
        q_factor, q_unit = _loading_factor(items, component)
        notes = []
        if p_factor != 1.0:
            notes.append(f"pressure from {p_unit} to bar")
        if q_factor != 1.0:
            notes.append(f"loading from {q_unit} to mol/kg")
        kind = (items.get("_exptl_isotherm_type") or "").strip().lower()
        if amount_name != "_adsorp_amount_absolute" and (kind in ("excess", "net") or amount_name.endswith(("excess", "net"))):
            notes.append(f"the file gives {kind or amount_name.rsplit('_', 1)[-1]} loadings, MixIsoBench needs absolute loadings")
        f, q, left = [], [], 0
        for p_text, q_text in zip(loop[pressure_name], amounts):
            pressure = _number(p_text, pressure_name) * p_factor
            loading = _number(q_text, amount_name) * q_factor
            if pressure <= 0 or loading < 0:
                left += 1
                continue
            f.append(pressure)
            q.append(loading)
        if left:
            notes.append(f"{left} point{'s' if left > 1 else ''} with zero pressure or negative loading left out")
        if any("_desorp_" in name for table in loops for name in table):
            notes.append("desorption branch not used")
        found.append({"material": _material(items), "component": component, "T_K": _temperature(items),
                      "f_bar": f, "q_mol_kg": q, "notes": notes})
    if not found:
        raise ValueError("AIF: no adsorption loop with _adsorp_amount")
    return found


def _text(fields, rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def _show(value):
    return f"{value:.10g}"


def pure_table(texts):
    """One pure-component isotherm table from one text or more. Each text is an AIF or a MixIsoBench CSV table.

    Returns (CSV text, notes). Several AIF files, one for each temperature, make one table.
    """
    texts = [texts] if isinstance(texts, str) else list(texts)
    rows, notes = [], []
    for position, text in enumerate(texts, 1):
        if is_aif(text):
            for isotherm in isotherms(text):
                rows += [{"material": isotherm["material"], "component": isotherm["component"],
                          "T_K": _show(isotherm["T_K"]), "f_bar": _show(f), "q_mol_kg": _show(q)}
                         for f, q in zip(isotherm["f_bar"], isotherm["q_mol_kg"])]
                notes += [f"{isotherm['component'] or 'file ' + str(position)} at {_show(isotherm['T_K'])} K: {note}"
                          for note in isotherm["notes"]]
        else:
            reader = csv.DictReader(io.StringIO(text.lstrip("﻿")))
            missing = {"T_K", "f_bar", "q_mol_kg"} - set(reader.fieldnames or [])
            if missing:
                raise ValueError(f"file {position}: missing columns {', '.join(sorted(missing))}. "
                                 "The file is not an AIF and not a pure-component isotherm table")
            rows += [{name: (row.get(name) or "").strip() for name in PURE_FIELDS} for row in reader]
    for name in ("component", "material"):
        if len({row[name] for row in rows if row[name]}) > 1:
            raise ValueError(f"The files of one pure-component isotherm have more than one {name}: "
                             + ", ".join(sorted({row[name] for row in rows if row[name]})))
    if not rows:
        raise ValueError("The files have no isotherm points")
    return _text(PURE_FIELDS, rows), notes


def states_table(text, order=None):
    """A binary states table from a mixture AIF with two components. Returns (CSV text, notes).

    ``order`` is (component 1, component 2) of the pure-component tables. If the AIF has the components in
    the opposite order, the table exchanges them.
    """
    rows, notes = [], []
    for items, loops in parse(text):
        _, first, loop = _column(loops, "_adsorp_amount_component_1")
        if first is None:
            continue
        if any(name.endswith("_component_3") for name in loop):
            raise ValueError("AIF: the mixture has more than two components. MixIsoBench calculates binary mixtures")
        if "_adsorp_amount_component_2" not in loop:
            raise ValueError("AIF: the mixture loop needs _adsorp_amount_component_1 and _adsorp_amount_component_2")
        kind = _unit(items.get("_units_composition_type") or "mole_fraction")
        if kind not in ("molefraction", "molfraction"):
            raise ValueError(f"AIF: composition type {items.get('_units_composition_type')!r} is not supported. "
                             "Use mole_fraction")
        _, labels, _ = _column(loops, "_adsorptive_component_formula", "_adsorptive_component_name")
        labels = [_component(label) for label in (labels or ["1", "2"])][:2]
        p_factor, p_unit = _pressure_factor(items)
        q_factor, q_unit = _loading_factor({**items, "_adsorptive_molecular_weight": None}, "")
        if _unit(q_unit) in _MASS_LOADING:
            raise ValueError("AIF: give the loadings of a mixture in mmol/g, mol/kg or cm3(STP)/g")
        temperature = _temperature(items)
        swap = bool(order) and [str(v) for v in order] == labels[::-1]
        count = len(first)
        for k in range(count):
            q1 = _number(first[k], "_adsorp_amount_component_1") * q_factor
            q2 = _number(loop["_adsorp_amount_component_2"][k], "_adsorp_amount_component_2") * q_factor
            if "_adsorp_fugacity_component_1" in loop and "_adsorp_fugacity_component_2" in loop:
                f1 = _number(loop["_adsorp_fugacity_component_1"][k], "_adsorp_fugacity_component_1") * p_factor
                f2 = _number(loop["_adsorp_fugacity_component_2"][k], "_adsorp_fugacity_component_2") * p_factor
                pressure, y1 = f1 + f2, f1 / (f1 + f2)
            else:
                if "_adsorp_pressure" not in loop or "_adsorp_composition_component_1" not in loop:
                    raise ValueError("AIF: the mixture loop needs _adsorp_pressure and _adsorp_composition_component_1")
                pressure = _number(loop["_adsorp_pressure"][k], "_adsorp_pressure") * p_factor
                y1 = _number(loop["_adsorp_composition_component_1"][k], "_adsorp_composition_component_1")
                if "_adsorp_composition_component_2" in loop:
                    y2 = _number(loop["_adsorp_composition_component_2"][k], "_adsorp_composition_component_2")
                    if abs(y1 + y2 - 1) > 1e-6:
                        raise ValueError("AIF: the mole fractions of the two components must add to 1")
            if swap:
                y1, q1, q2 = 1 - y1, q2, q1
            rows.append({"material": _material(items), "component_1": labels[1] if swap else labels[0],
                         "component_2": labels[0] if swap else labels[1], "state_id": f"aif-{len(rows) + 1}",
                         "T_K": _show(temperature), "P_bar_abs": _show(pressure), "y1": _show(y1),
                         "q1_ref_mol_kg": _show(q1), "q2_ref_mol_kg": _show(q2)})
        if p_factor != 1.0:
            notes.append(f"pressure from {p_unit} to bar")
        if q_factor != 1.0:
            notes.append(f"loading from {q_unit} to mol/kg")
        if swap:
            notes.append("components exchanged to the order of the pure-component tables")
        kind = (items.get("_exptl_isotherm_type") or "").strip().lower()
        if kind in ("excess", "net"):
            notes.append(f"the file gives {kind} loadings, MixIsoBench needs absolute loadings")
    if not rows:
        raise ValueError("AIF: no mixture loop with _adsorp_amount_component_1. "
                         "A binary states table needs a mixture AIF or a CSV table")
    return _text(STATE_FIELDS, rows), notes
