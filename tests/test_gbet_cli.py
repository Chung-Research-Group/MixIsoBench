import csv
import json
from pathlib import Path

import numpy as np
import pytest

from mixture_isotherms.cli import main


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "special" / "gbet_anatase"


def run(tmp_path, doc, states=None, *extra):
    input_path = tmp_path / "parameters.json"
    input_path.write_text(json.dumps(doc), encoding="utf-8")
    output = tmp_path / "predictions.csv"
    args = ["predict", "--workflow", "gBET_VLE", "--pure-1", str(EXAMPLE / "pure_1.csv"),
            "--pure-2", str(EXAMPLE / "pure_2.csv"), "--states", str(states or EXAMPLE / "states.csv"),
            "--gbet-input", str(input_path), "--output", str(output), *extra]
    assert main(args) == 0
    with output.open() as handle:
        return list(csv.DictReader(handle))


@pytest.fixture
def doc():
    return json.loads((EXAMPLE / "parameters.json").read_text(encoding="utf-8"))


def test_physical_example_outputs_component_loadings(tmp_path, doc):
    result = run(tmp_path, doc)
    assert len(result) == 3
    for row in result:
        assert row["status"] == "ok"
        assert row["outside_pure_range"] == "false"
        assert [row["component_1"], row["component_2"]] == ["O2", "N2"]
    np.testing.assert_allclose(
        [[float(row["q1_pred_mol_kg"]), float(row["q2_pred_mol_kg"])] for row in result],
        [[.063, .093], [.107, .103], [.202, .123]], atol=.004, rtol=0)


def test_absent_dew_and_bulk_condensation_return_no_scores(tmp_path, doc):
    states = tmp_path / "test_states.csv"
    states.write_text("material,state_id,T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg\n"
                      "anatase,different_y,78.2,.1,.5,.061,.091\n"
                      "anatase,above_dew,78.2,.45,.502,.02,.04\n", encoding="utf-8")
    summary = tmp_path / "scores.csv"
    comparison = tmp_path / "comparison.csv"
    rows = run(tmp_path, doc, states, "--summary", str(summary), "--comparison", str(comparison))
    assert [row["status"] for row in rows] == ["requires_vle", "outside_model_domain"]
    for row in rows:
        assert row["q1_pred_mol_kg"] == row["q2_error_mol_kg"] == ""
    with summary.open() as handle:
        scores = list(csv.DictReader(handle))
    assert scores and all(row["mae_mol_kg"] == "" and row["n_mae"] == "0" for row in scores)
    with comparison.open() as handle:
        ranked = list(csv.DictReader(handle))
    assert ranked and all(row["mae_rank"] == row["mape_rank"] == "" for row in ranked)


def test_model_labels_must_match_pure_inputs(tmp_path, doc, capsys):
    doc["components"].reverse()
    with pytest.raises(SystemExit) as err:
        run(tmp_path, doc)
    assert err.value.code == 2
    assert "does not match" in capsys.readouterr().err


@pytest.mark.parametrize("field,bad", [("tau12", {}), ("capacity_phi_mol_kg", [1., 2.]),
                                        ("affinity_bar_inv", [1., None]), ("area_ratios", [0., 1.])])
def test_malformed_parameters_have_clear_cli_errors(tmp_path, doc, capsys, field, bad):
    doc["isotherms"][0]["parameters"][field] = bad
    with pytest.raises(SystemExit) as err:
        run(tmp_path, doc)
    assert err.value.code == 2
    diagnostic = capsys.readouterr().err
    assert diagnostic and "Traceback" not in diagnostic
