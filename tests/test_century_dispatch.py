import csv
import io
import json
from pathlib import Path

import numpy as np
import pytest

from mixture_isotherms import cli, web
from mixture_isotherms.equal_loading import cook_basmadjian
from mixture_isotherms.core import model_inputs

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/synthetic"


def test_equal_loading_graphical_construction():
    # Independent evaluation: two straight unary isotherms yield limiting alpha = H2/H1.
    p = np.array([0., 1., 2., 4.])
    gas1, gas2 = (p, 2*p), (p, p)
    fit = cook_basmadjian.train("Cook_Basmadjian", [gas1, gas2])
    y, pressure = 0.3, 1.2
    x = 2*y / (2*y + 1-y)
    fraction = np.log(y/x) / np.log(.5)
    total = (2-fraction)*pressure
    state = np.array([y,1-y])*pressure
    result = fit(state)
    np.testing.assert_allclose(result[:2], [x*total,(1-x)*total])
    assert not result[2]
    swapped = cook_basmadjian.train("Cook_Basmadjian", [gas2,gas1])(state[::-1])
    np.testing.assert_allclose(swapped[:2], result[1::-1])
    np.testing.assert_allclose(fit([2.,0.])[:2], [4.,0.])
    assert fit([1., 3.])[2]           # equal uptake exceeds one measured unary table
    same = cook_basmadjian.train("Cook_Basmadjian", [gas1,gas1])
    np.testing.assert_allclose(same(state)[:2], 2*state)
    with pytest.raises(ValueError, match="increasing"):
        cook_basmadjian.train("Cook_Basmadjian", [(p, [0.,1.,.9,1.3]), gas2])


def test_material_and_component_identity():
    labels = {"material": "demo", "component_1": "A", "component_2": "B"}
    item = {"workflow":"Ruthven_cage", "T_K":300, "parameters":{"cage_density_mol_kg":3.}}
    data = {"material":"demo", "components":["B","A"], "conditions":[item]}
    with pytest.raises(ValueError,match="order"):
        model_inputs.parse(data,labels,cli.T_TOL_K)
    data.update(components=["A","B"], conditions=[item,item])
    with pytest.raises(ValueError,match="temperatures"):
        model_inputs.parse(data,labels,cli.T_TOL_K)


@pytest.mark.parametrize(("wf", "params"), [
    ("Ruthven_cage", {"cage_density_mol_kg": 4.0, "molecular_volume_fractions": [0.14, 0.12]}),
    ("Ustinov_cavity", {"cage_density_mol_kg": 0.8, "max_occupancy": 8, "free_energy_degree": 2}),
    ("MSAM_Jensen", {"wall_fraction": 0.65}),
])
def test_supplemental_inputs_match_cli_and_browser_at_the_correct_temperature(tmp_path, wf, params):
    p1,p2 = [EXAMPLE/f"pure_{i}.csv" for i in (1,2)]
    states=EXAMPLE/"validation.csv"
    curves, labels=cli.read_pure_pair(p1,p2)
    temp = next(iter(curves[0]))
    payload={"material":labels["material"], "components":[labels["component_1"],labels["component_2"]],
             "conditions":[{"workflow":wf, "T_K":temp, "parameters":params}]}
    paramfile=tmp_path/"geometry.json"
    paramfile.write_text(json.dumps(payload))
    result=tmp_path/"pred.csv"
    args=["predict","--pure-1",str(p1),"--pure-2",str(p2),"--states",str(states),
          "--workflow",wf,"--output",str(result)]
    assert cli.main(args + ["--model-inputs", str(paramfile)]) == 0
    with result.open(newline="") as f:
        predicted=list(csv.DictReader(f))
    session=web.Session(p1.read_text(),p2.read_text(),states=states.read_text(),model_inputs=payload)
    row = next(row for row in session.catalog() if row["workflow"] == wf)
    assert not row["missing"] and not row["binary"]
    _, via_web=session.evaluate([wf],session.states)
    assert all(r["n_binary_states_supplied"] == "0" for r in predicted)
    assert all(r["status"] in ("ok","extrapolated") for r in predicted)
    for col in ("q1_pred_mol_kg","q2_pred_mol_kg"):
        np.testing.assert_allclose([float(r[col]) for r in predicted],[r[col] for r in via_web])
    payload["conditions"][0]["T_K"] += 10
    paramfile.write_text(json.dumps(payload))
    assert cli.main(args + ["--model-inputs", str(paramfile)]) == 0
    assert all(r["status"]=="requires_model_inputs" for r in csv.DictReader(io.StringIO(result.read_text())))
