import csv
import json
from pathlib import Path

import numpy as np
import pytest

from mixture_isotherms.cli import main


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "special" / "wilkins_f200"


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(tmp_path, states=None, extra=()):
    out = tmp_path / "result.csv"
    args = ["predict", "--workflow", "67", "--pure-1", str(EXAMPLE/"pure_CO2.csv"),
            "--pure-2", str(EXAMPLE/"pure_H2O.csv"), "--states", str(states or EXAMPLE/"states.csv"),
            "--output", str(out), *map(str, extra)]
    assert main(args) == 0
    return read(out)


def test_unassessed_pure_data_reproduce_the_three_published_branches(tmp_path):
    expected = read(EXAMPLE/"published_parameter_predictions.csv")
    for row in run(tmp_path):
        assert (row["status"], row["wilkins_pure_models"], row["wilkins_pure_basis"]) == (
            "selection_pending", "DSL/BET", "AICc")
        assert not row["q1_pred_mol_kg"]
        alternatives = json.loads(row["wilkins_candidates"])
        assert set(alternatives) == {"PP", "PN", "EES"}
        for ref in expected:
            if ref["state_id"] == row["state_id"]:
                np.testing.assert_allclose(alternatives[ref["pairing"]],
                                           [float(ref["q_CO2_mol_kg"]), float(ref["q_H2O_mol_kg"])],
                                           atol=1e-6, rtol=0)
        assert float(row["wilkins_q1_min_mol_kg"]) == min(q[0] for q in alternatives.values())
        assert float(row["wilkins_q2_max_mol_kg"]) == max(q[1] for q in alternatives.values())


def test_calibration_selects_against_disjoint_references(tmp_path):
    states = read(EXAMPLE/"states.csv")
    expected = read(EXAMPLE/"published_parameter_predictions.csv")
    def with_reference(state, pairing):
        row = next(r for r in expected if r["pairing"] == pairing and r["state_id"] == state["state_id"])
        return dict(state, q1_ref_mol_kg=row["q_CO2_mol_kg"], q2_ref_mol_kg=row["q_H2O_mol_kg"])
    calibrant = tmp_path/"calibration.csv"
    holdout = tmp_path/"holdout.csv"
    write(calibrant, [with_reference(states[0], "PN")])
    for other in ("PP", "EES"):
        write(holdout, [with_reference(states[1], other)])
        row, = run(tmp_path, holdout, ["--calibration", calibrant])
        assert (row["wilkins_pairing"], row["wilkins_selection_basis"]) == ("PN", "binary_calibration")
        assert row["n_binary_states_supplied"] == "1"
        assert float(row["q2_abs_error_mol_kg"]) > 0
    with pytest.raises(SystemExit):
        run(tmp_path, calibrant, ["--calibration", calibrant])


def test_cli_decisions_and_temperatures(tmp_path, capsys):
    source = EXAMPLE / "guide_inputs.json"
    assert main(["wilkins", str(source)]) == 0
    decision = tmp_path/"saved.json"
    decision.write_text(capsys.readouterr().out, encoding="utf-8")
    row = run(tmp_path, extra=["--wilkins-decision", decision])[1]
    assert (row["wilkins_pairing"], row["wilkins_pure_basis"], row["wilkins_selection_basis"]) == (
        "EES", "user_assessed", "trial_observed")
    data = json.loads((EXAMPLE/"model_inputs.json").read_text())
    data["conditions"][0]["T_K"] += 5
    file = tmp_path/"other.json"
    file.write_text(json.dumps(data))
    row = run(tmp_path, extra=["--model-inputs", file])[1]
    assert (row["status"], row["wilkins_pure_basis"]) == ("selection_pending", "AICc")
    data["conditions"][0]["parameters"]["components"].reverse()
    file.write_text(json.dumps(data))
    with pytest.raises(SystemExit):
        run(tmp_path, extra=["--model-inputs", file])


def test_multi_temperature_override_applies_only_at_its_temperature(tmp_path):
    # Identical curves isolate the temperature routing from changes in pure physics.
    pure_files = []
    for filename in ("pure_CO2.csv", "pure_H2O.csv"):
        at_303 = read(EXAMPLE/filename)
        path = tmp_path/filename
        write(path, at_303 + [dict(r, T_K="313.15") for r in at_303])
        pure_files.append(path)
    base_state = read(EXAMPLE/"states.csv")[0]
    states = tmp_path/"states.csv"
    write(states, [base_state, dict(base_state, T_K="313.15", state_id="unassessed")])
    out = tmp_path/"results.csv"
    assert main(["predict", "--workflow", "67", "--pure-1", str(pure_files[0]),
                 "--pure-2", str(pure_files[1]), "--states", str(states), "--output", str(out),
                 "--model-inputs", str(EXAMPLE/"model_inputs.json")]) == 0
    prescribed, automatic = read(out)
    assert (prescribed["status"], prescribed["wilkins_pairing"], prescribed["wilkins_pure_basis"]) == (
        "ok", "EES", "user_assessed")
    assert (automatic["status"], automatic["wilkins_pure_basis"]) == ("selection_pending", "AICc")
    assert set(json.loads(automatic["wilkins_candidates"])) == {"PP", "PN", "EES"}


def test_sparse_unary_requests_fit_assessment():
    from mixture_isotherms.multilayer.wilkins_auto import assess_pure_inputs
    from mixture_isotherms.multilayer.wilkins_prediction import SelectionPending
    f = np.array([0., .1, .5, 1., 2.])
    data = (f, 2*f/(1+f))
    with pytest.raises(SelectionPending, match="AICc"):
        assess_pure_inputs([data, data], ["a", "b"])
