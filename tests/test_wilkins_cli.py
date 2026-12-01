import json
from pathlib import Path

import pytest

from mixture_isotherms.cli import main
from mixture_isotherms.web import call


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "special" / "wilkins_f200" / "guide_inputs.json"


def test_f200_guide_matches_browser_dispatch(capsys):
    assert main(["wilkins", str(EXAMPLE)]) == 0
    decision = json.loads(capsys.readouterr().out)
    assert decision["first_pairing"] == "EES"
    assert decision["used_binary_data"] is True
    assert decision == json.loads(call("wilkins_guide", EXAMPLE.read_text(encoding="utf-8")))


def test_replay_browser_export(tmp_path, capsys):
    inputs = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    inputs.update(coadsorption="unknown", evidence="none")
    path = tmp_path / "record.json"
    path.write_text(json.dumps({"inputs": inputs, "decision": {"first_pairing": "EES"}}), encoding="utf-8")
    assert main(["wilkins", str(path)]) == 0
    replay = json.loads(capsys.readouterr().out)
    assert replay["first_pairing"] is None
    assert replay["eligible_pairings"] == ["PP", "PN", "EES"]


def test_invalid_guide_input_has_cli_error(tmp_path, capsys):
    path = tmp_path / "inputs.json"
    path.write_text("[]", encoding="utf-8")
    with pytest.raises(SystemExit) as error:
        main(["wilkins", str(path)])
    assert error.value.code == 2
    assert "components" in capsys.readouterr().err
