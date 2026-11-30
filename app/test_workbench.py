import csv
from io import BytesIO, StringIO
from pathlib import Path

from streamlit.testing.v1 import AppTest

from demo import synthetic_inputs
from mixture_isotherms.cli import main as cli
from workbench import DEFAULT_WORKFLOWS, calculate


APP = Path(__file__).with_name("workbench.py")


def test_demo_equals_cli_and_preserves_spd_output(tmp_path):
    inputs = synthetic_inputs()
    predictions, _ = calculate(inputs, DEFAULT_WORKFLOWS, None)
    command = ["predict"]
    for key, content in inputs.items():
        target = tmp_path / f"{key}.csv"
        target.write_bytes(content)
        command.extend(["--" + key.replace("_", "-"), str(target)])
    for workflow in DEFAULT_WORKFLOWS:
        command.extend(["--workflow", workflow])
    out = tmp_path / "cli.csv"
    assert cli(command + ["--output", str(out)]) == 0
    assert out.read_bytes() == predictions
    rows = list(csv.DictReader(StringIO(predictions.decode())))
    assert len(rows) == 7 * 3
    for row in rows:
        if row["workflow"] == "RAST_DSL_SPD":
            assert row["status"] == "composition_only", row
            assert abs(float(row["x1_pred"]) + float(row["x2_pred"]) - 1) < 1e-9
            assert row["q1_pred_mol_kg"] == row["q2_pred_mol_kg"] == ""
        else:
            assert row["status"] == "ok", row
            assert float(row["q1_pred_mol_kg"]) > 0


def test_browser_demo():
    app = AppTest.from_file(str(APP), default_timeout=120).run()
    assert not app.exception
    assert set(DEFAULT_WORKFLOWS) <= set(app.multiselect[0].options)
    app.button[0].click().run()
    assert not app.exception and not app.error
    raw, _ = app.session_state["prediction_result"][1]
    assert len(BytesIO(raw).readlines()) == 22
    app.selectbox[2].select("x1").run()
    assert not app.exception
    app.radio[0].set_value("Upload CSV files").run()
    assert not app.exception and len(app.get("file_uploader")) == 4
    app.button[0].click().run()
    assert app.error and not app.exception
