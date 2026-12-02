"""The formal model cards: one card for each model, current with the registry and the code, valid statements."""

import importlib.util
import json
from pathlib import Path

import pytest

from mixture_isotherms.core.registry import numbered_workflows

ROOT = Path(__file__).resolve().parents[1]
FORMAL = ROOT / "formal"
spec = importlib.util.spec_from_file_location("build_formal_cards", ROOT / "tools" / "build_formal_cards.py")
cards_tool = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cards_tool)

STATEMENT_KEYS = {"status", "symbols", "hypotheses", "equations", "domain", "notes", "workflow_constraints", "properties"}
PROPERTY_IDS = {p["id"] for p in cards_tool.PROPERTIES}


@pytest.fixture(scope="module")
def built():
    return cards_tool.build()


def test_each_model_has_one_card_and_each_workflow_one_model(built):
    registry = numbered_workflows()
    assert {c["name"] for c in built.values()} == {r["model_form"] for r in registry.values()}
    listed = [w["id"] for c in built.values() for w in c["workflows"]]
    assert sorted(listed) == sorted(registry)
    assert len({c["lean_module"] for c in built.values()}) == len(built)


def test_cards_are_current(built):
    files = cards_tool.render(built)
    for name, text in files.items():
        path = FORMAL / name
        assert path.exists() and path.read_text(encoding="utf-8") == text, (
            f"{name} is not current: run python tools/build_formal_cards.py")
    on_disk = {f"models/{p.name}" for p in (FORMAL / "models").glob("*.json")}
    assert on_disk == {n for n in files if n.startswith("models/")}


def test_every_card_names_a_module_and_its_file(built):
    for card in built.values():
        assert card["implementation"], card["id"]
        for module in card["implementation"]:
            assert (ROOT / module["file"]).is_file()
        for workflow in card["workflows"]:
            assert workflow["modules"], workflow["id"]


@pytest.mark.parametrize("path", sorted((FORMAL / "statements").glob("*.json")), ids=lambda p: p.stem)
def test_statement_file_is_valid(path, built):
    statement = json.loads(path.read_text(encoding="utf-8"))
    assert path.stem in built
    assert set(statement) <= STATEMENT_KEYS
    assert statement["status"] in ("drafted", "formalized")
    assert statement["hypotheses"] and statement["equations"] and statement["symbols"]
    for symbol in statement["symbols"]:
        assert set(symbol) == {"symbol", "meaning", "unit"}
    ids = [e["id"] for e in statement["equations"]]
    assert len(ids) == len(set(ids))
    for equation in statement["equations"]:
        assert set(equation) == {"id", "latex"} and equation["latex"]
    workflows = {w["id"] for w in built[path.stem]["workflows"]}
    assert set(statement.get("workflow_constraints", {})) <= workflows
    seen = set()
    for prop in statement["properties"]:
        assert prop["id"] in PROPERTY_IDS and prop["id"] not in seen
        seen.add(prop["id"])
        status = prop["status"]
        assert status in cards_tool.STATUSES
        if status in ("holds", "holds_if"):
            assert prop.get("derivation")
        if status == "holds_if":
            assert prop.get("condition")
        if status == "fails":
            assert prop.get("counterexample")
        if status == "supported_numerically":
            assert prop.get("note")
        if "counterexample" in prop:
            example = prop["counterexample"]
            assert {"workflow", "parameters", "fugacities_bar", "observation"} <= set(example)
            assert set(example) <= {"workflow", "parameters", "fugacities_bar", "observation", "expected"}
            assert set(example.get("expected", {})) <= {"q", "J"}
            assert example["workflow"] in workflows
    assert seen == PROPERTY_IDS


def test_cards_follow_the_schema(built):
    jsonschema = pytest.importorskip("jsonschema")
    schema = json.loads((FORMAL / "schema" / "model-card.schema.json").read_text(encoding="utf-8"))
    validator = jsonschema.Draft202012Validator(schema)
    for card in built.values():
        errors = sorted(validator.iter_errors(card), key=str)
        assert not errors, (card["id"], [e.message for e in errors[:3]])


def test_no_em_dash_in_the_hand_written_files():
    files = [*(FORMAL / "statements").glob("*.json"), FORMAL / "README.md", ROOT / "tools" / "README.md",
             ROOT / "docs" / "README.md", FORMAL / "schema" / "model-card.schema.json"]
    for path in files:
        assert "—" not in path.read_text(encoding="utf-8"), path
