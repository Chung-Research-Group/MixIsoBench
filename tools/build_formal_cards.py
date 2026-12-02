"""Write one model card for each model of the registry, for a formal (Lean) library.

The cards are in formal/models. Each card collects the facts about one model that a person needs to state
the model in Lean: the workflows and their fit constraints, the sources, the ingredients, the modules and
functions that compute the model (file and line numbers), the documentation of these modules with the
equation numbers of the sources, and the tests that check the code. The formal statement in
formal/statements/<id>.json, if it exists, is copied into the card of the same model.

Run from the repository root:

    python tools/build_formal_cards.py          # write the cards
    python tools/build_formal_cards.py --check  # exit 1 if a card is not current
"""

import argparse
import ast
import importlib
import json
import pkgutil
import re
import sys
import unicodedata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mixture_isotherms  # noqa: E402
from mixture_isotherms.core.registry import ATTRIBUTES, numbered_workflows  # noqa: E402

FORMAL = ROOT / "formal"
PACKAGE = "mixture_isotherms"
SCHEMA_VERSION = 1

# These workflows have no IDS entry in a module. The package documentation names the module.
MODULE_OVERRIDES = {
    "IAST_L": "mixture_isotherms.core.models",
    "IAST_DSL": "mixture_isotherms.core.models",
    "DSL_free_aligned": "mixture_isotherms.core.models",
    "DSL_free_crossed": "mixture_isotherms.core.models",
    "IAST_T": "mixture_isotherms.core.models",
    "IAST_T_generalized": "mixture_isotherms.core.models",
    "gBET_VLE": "mixture_isotherms.multilayer.gbet",
}
# core.temperature wraps other modules for fits at several temperatures. It does not compute a model.
WRAPPERS = {"mixture_isotherms.core.temperature"}
SKIP = {"app", "web", "cli", "workbench"}  # package parts that hold no model
# Modules that every workflow can use. They hold no model equation, so a card does not list them.
INFRASTRUCTURE = {f"{PACKAGE}.core.{name}" for name in (
    "registry", "aif", "benchmark", "comparison", "composer", "temperature", "model_inputs", "heatfit",
    "_paper_archive")}

# Properties of a mixture model of two gases. A statement file gives the status of each property for its
# model. The test words find the tests whose names suggest the property. A person must read those tests.
PROPERTIES = [
    {"id": "absent_component_limit", "lean_name": "absent_component_limit",
     "statement": "If the partial fugacity of gas j is zero, the loading of gas j is zero and the loading of "
                  "gas i is its pure-component isotherm at the partial fugacity of gas i.",
     "words": ("absent_component", "pure_limit", "pure_component", "single_component", "zero_fugacity")},
    {"id": "component_order_invariance", "lean_name": "swap_invariant",
     "statement": "If the labels of the two gases and their parameters are exchanged, the predicted loadings "
                  "are exchanged.",
     "words": ("swap", "permut", "component_order", "gas_order", "either_order", "order_of_the_gases")},
    {"id": "identical_gases_limit", "lean_name": "identical_gases",
     "statement": "For two gases with the same parameters, the total loading is the pure-component isotherm at "
                  "the total fugacity F = f_1 + f_2, and q_i F = f_i (q_1 + q_2).",
     "words": ("identical",)},
    {"id": "nonnegative_loadings", "lean_name": "loading_nonneg",
     "statement": "The loadings are not negative at nonnegative partial fugacities in the domain of the model.",
     "words": ("nonneg",)},
    {"id": "gibbs_symmetry", "lean_name": "gibbs_symmetry",
     "statement": "At f_1, f_2 > 0, the Jacobian matrix J_ij = d q_i / d ln f_j is symmetric (J_12 = J_21). This holds "
                  "if the loadings are the derivatives q_i = d Phi / d ln f_i of one potential Phi(ln f_1, ln f_2).",
     "words": ("symmetr", "reciproc")},
    {"id": "thermodynamic_stability", "lean_name": "response_psd",
     "statement": "At f_1, f_2 > 0, the symmetric part of the Jacobian matrix J_ij = d q_i / d ln f_j has no "
                  "negative eigenvalue. If J is the Hessian of a potential, this is convexity of the potential in "
                  "(ln f_1, ln f_2).",
     "words": ("eigen", "stabil")},
]
STATUSES = ("holds", "holds_if", "fails", "supported_numerically", "unchecked")
# A number of an equation: 12, 12a, A3, 5.31. A list goes on only after a comma, "and", "to" or a dash, and not to a year.
EQ_NUMBER = r"\(?[A-Z]?\d{1,3}(?:\.\d+)?[a-z]?\)?"
EQ_MENTION = re.compile(r"\b(Eqs?|eqs?|[Ee]quations?)\.?\s*(" + EQ_NUMBER + r")"
                        r"((?:\s*(?:,|and|to|-|–)\s*(?!\d{4}\b)" + EQ_NUMBER + r"(?![\d/]))*)")
DOI = re.compile(r"\b10\.\d{4,9}/[^\s,;()\]]+[^\s,;()\].]")
# Lean names: a parenthetical acronym after a name of two or more words is dropped, unless listed here.
LEAN_NAMES = {"Adsorbed solution theory (AST-aNRTL)": "AdsorbedSolutionTheoryANRTL"}


def ascii_words(text):
    text = re.sub("[‐-―−]", "-", text)
    return unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode()


def slug(text):
    text = ascii_words(text)
    return re.sub(r"-+", "-", re.sub(r"[^a-z0-9]+", "-", text.lower())).strip("-")


def camel(text):
    text = ascii_words(text)
    words = [w for w in re.split(r"[^A-Za-z0-9]+", text) if w]
    name = "".join(w if w.isupper() else w[:1].upper() + w[1:] for w in words)
    return name if name[:1].isalpha() else "M" + name


def lean_name(form):
    if form in LEAN_NAMES:
        return LEAN_NAMES[form]
    match = re.fullmatch(r"(.+?)\s*\(([^\s,()]+)\)", form)
    if match and len(match[1].split()) >= 2:
        return camel(match[1])
    return camel(form)


def module_file(name):
    """Source file of a package module in this repository (not of an installed copy)."""
    base = ROOT / "src" / Path(*name.split("."))
    return base / "__init__.py" if base.is_dir() else base.with_suffix(".py")


def is_module(name):
    base = ROOT / "src" / Path(*name.split("."))
    return (base / "__init__.py").is_file() or base.with_suffix(".py").is_file()


def relative(path):
    return path.relative_to(ROOT).as_posix()


def skipped(name):
    parts = name.split(".")
    return any(part in SKIP for part in parts) or name in WRAPPERS


def module_owners(workflows):
    owners = {}
    for info in pkgutil.walk_packages([str(ROOT / "src" / PACKAGE)], PACKAGE + "."):
        if skipped(info.name):
            continue
        module = importlib.import_module(info.name)
        ids = getattr(module, "IDS", None)
        if isinstance(ids, (set, frozenset, tuple, list, dict)):
            for workflow in ids:
                if workflow in workflows:
                    owners.setdefault(workflow, info.name)
    owners.update(MODULE_OVERRIDES)
    missing = sorted(set(workflows) - set(owners))
    if missing:
        raise SystemExit(f"No module for workflows: {', '.join(missing)}")
    return owners


def absolute_import(node, module_name, is_package):
    if node.level == 0:
        return node.module if node.module and node.module.split(".")[0] == PACKAGE else None
    parts = module_name.split(".")
    base = parts if is_package else parts[:-1]
    base = base[:len(base) - node.level + 1]
    return ".".join(base + ([node.module] if node.module else []))


def package_imports(nodes, module_name, is_package):
    """Package modules that these AST nodes import. A name is a module if its file exists in src/."""
    found = []
    for node in nodes:
        if isinstance(node, ast.ImportFrom):
            target = absolute_import(node, module_name, is_package)
            if target is None:
                continue
            for alias in node.names:
                candidate = f"{target}.{alias.name}"
                found.append(candidate if is_module(candidate) else target)
        elif isinstance(node, ast.Import):
            found += [a.name for a in node.names if a.name.split(".")[0] == PACKAGE]
    return [n for n in dict.fromkeys(found)
            if n not in INFRASTRUCTURE and n != module_name and not skipped(n) and n != PACKAGE]


def parse(name):
    path = module_file(name)
    return ast.parse(path.read_text(encoding="utf-8")), path.name == "__init__.py"


def constant_set(node, names):
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return {node.value}
    if isinstance(node, (ast.Set, ast.Tuple, ast.List)):
        return {e.value for e in node.elts if isinstance(e, ast.Constant) and isinstance(e.value, str)}
    if isinstance(node, ast.Name):
        return names.get(node.id, set())
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.BitOr):
        return constant_set(node.left, names) | constant_set(node.right, names)
    if isinstance(node, ast.Call) and getattr(node.func, "id", None) in ("set", "frozenset") and node.args:
        return constant_set(node.args[0], names)
    return set()


def branch_delegates(module_name, workflow):
    """Modules imported in the branch of a train function that handles this workflow."""
    tree, is_package = parse(module_name)
    names = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            names[node.targets[0].id] = constant_set(node.value, names)
    for function in (n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "train"):
        for node in ast.walk(function):
            if not isinstance(node, ast.If) or not isinstance(node.test, ast.Compare):
                continue
            test = node.test
            if not (isinstance(test.left, ast.Name) and test.left.id == "workflow" and len(test.ops) == 1):
                continue
            values = constant_set(test.comparators[0], names)
            if isinstance(test.ops[0], (ast.Eq, ast.In)) and workflow in values:
                inner = [n for stmt in node.body for n in ast.walk(stmt)]
                return package_imports(inner, module_name, is_package)
    return []


def all_imports(name):
    tree, is_package = parse(name)
    return package_imports(list(ast.walk(tree)), name, is_package)


def describe_module(name):
    path = module_file(name)
    tree, is_package = parse(name)
    doc = (ast.get_docstring(tree) or "").strip()
    functions = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            text = (ast.get_docstring(node) or "").strip()
            functions.append({"name": node.name, "kind": "class" if isinstance(node, ast.ClassDef) else "function",
                              "lines": [node.lineno, node.end_lineno],
                              "doc": text.split("\n\n")[0].replace("\n", " ") if text else ""})
    mentions = []
    texts = [doc] + [f["doc"] for f in functions]
    for text in texts:
        for match in EQ_MENTION.finditer(text):
            first = match.group(2).strip("()")
            rest = re.sub(r"[()]", "", match.group(3))
            rest = re.sub(r"\s*(,|and|to|-|–)\s*",
                          lambda m: {",": ", ", "and": " and "}.get(m.group(1), "–"), rest)
            plural = match.group(1).lower().startswith(("eqs", "equations")) or bool(rest.strip())
            mentions.append(("Eqs. " if plural else "Eq. ") + first + rest.rstrip())
    dois = sorted({m.group(0) for text in texts for m in DOI.finditer(text)})
    return {"module": name, "file": relative(path), "documentation": doc, "functions": functions,
            "source_equation_mentions": sorted(set(mentions)), "source_dois": dois,
            "imports": package_imports(tree.body, name, is_package)}


def implementation_modules(workflow, owner):
    """The owner, then every package module that the code for this workflow can reach by imports.

    In the owner, only the branch of its train function for this workflow counts, if it has one. From there the tool
    follows all imports (top-level and inside functions) of each module it reaches. The list can hold modules that a
    given input does not call; it does not miss a module that the code can call.
    """
    start = branch_delegates(owner, workflow)
    if not start:
        tree, is_package = parse(owner)
        start = package_imports(list(ast.walk(tree)), owner, is_package)
    seen, queue = [owner], list(start)
    while queue:
        name = queue.pop(0)
        if name in seen:
            continue
        seen.append(name)
        queue += [n for n in all_imports(name) if n not in seen]
    return seen


def test_functions(path):
    """Each test function of a test file with the text of its body (strings and names, no comments)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name.startswith("test_"):
            strings = [n.value for n in ast.walk(node) if isinstance(n, ast.Constant) and isinstance(n.value, str)]
            decorators = [n.value for d in node.decorator_list for n in ast.walk(d)
                          if isinstance(n, ast.Constant) and isinstance(n.value, (str, int))]
            out[node.name] = " ".join(map(str, strings + decorators))
    return out


def tests_for(rows, owner_modules):
    """Test functions that name a workflow of the model (or its number after --workflow), and all tests of a file
    named after a module that owns one of its workflows (test_<module>.py or test_<module>_*.py)."""
    ids = [r["workflow"] for r in rows]
    numbers = [r["row"] for r in rows]
    stems = {name.rsplit(".", 1)[1].lstrip("_") for name in owner_modules}
    found = {}
    for path in sorted((ROOT / "tests").glob("test_*.py")):
        if path.name in ("test_formal_cards.py", "test_formal_statements.py"):
            continue
        functions = test_functions(path)
        if any(path.stem == f"test_{s}" or path.stem.startswith(f"test_{s}_") for s in stems):
            hits = sorted(functions)
        else:
            hits = sorted(fn for fn, text in functions.items()
                          if any(re.search(rf"(?<![A-Za-z0-9_]){re.escape(w)}(?![A-Za-z0-9_])", text) for w in ids)
                          or any(re.search(rf"--workflow\s+{n}\b", text) for n in numbers))
        if hits:
            found[path.name] = hits
    return found


def tests_named_for(tests):
    named = {}
    for prop in PROPERTIES:
        hits = [f"tests/{name}::{fn}" for name, fns in tests.items() for fn in fns
                if any(w in fn.lower() for w in prop["words"])]
        named[prop["id"]] = sorted(hits)
    return named


def read_statements():
    statements = {}
    for path in sorted((FORMAL / "statements").glob("*.json")):
        statements[path.stem] = json.loads(path.read_text(encoding="utf-8"))
    return statements


def build():
    registry = numbered_workflows()
    owners = module_owners(registry)
    by_form = {}
    for row in registry.values():
        by_form.setdefault(row["model_form"], []).append(row)
    statements = read_statements()
    described = {}
    cards = {}
    for form, rows in by_form.items():
        rows.sort(key=lambda r: int(r["row"]))
        first = min(rows, key=lambda r: (int(r["origin_year"] or 9999), int(r["row"])))
        per_workflow = {r["workflow"]: implementation_modules(r["workflow"], owners[r["workflow"]])
                        for r in rows}
        modules = list(dict.fromkeys(m for names in per_workflow.values() for m in names))
        for name in modules:
            described.setdefault(name, describe_module(name))
        tests = tests_for(rows, sorted({owners[r["workflow"]] for r in rows}))
        named = tests_named_for(tests)
        card_id = slug(form)
        statement = statements.get(card_id, {})
        claims = {p["id"]: p for p in statement.get("properties", [])}
        properties = []
        for prop in PROPERTIES:
            entry = {"id": prop["id"], "lean_name": prop["lean_name"], "statement": prop["statement"],
                     "status": "unchecked"}
            entry.update({k: v for k, v in claims.get(prop["id"], {}).items() if k != "id"})
            entry["tests_named_for_property"] = named[prop["id"]]
            properties.append(entry)
        constraints = statement.get("workflow_constraints", {})
        cards[card_id] = {
            "schema_version": SCHEMA_VERSION,
            "id": card_id,
            "name": form,
            "family": rows[0]["model_family"],
            "lean_module": f"MixIsoBench.{camel(rows[0]['model_family'])}.{lean_name(form)}",
            "first_source": {"authors": first["origin_authors"],
                             "year": int(first["origin_year"]) if first["origin_year"] else None,
                             "url": first["origin_url"], "role": first["origin_role"]},
            "sources": sorted({u for r in rows for u in r["source_urls"].split(";") if u}),
            "ingredients": {name: sorted({r[name] for r in rows}) for name in ATTRIBUTES},
            "workflows": [{"id": r["workflow"], "number": int(r["row"]), "pure_input": r["pure_input"],
                           "fit": r["fit"], "site_assignment": r["assignment"],
                           "needs_binary_calibration": r["binary_calibration"] == "true",
                           "needs_site_capacity": r["site_capacity_required"] == "true",
                           "observable": r["observable"], "provenance": r["provenance"],
                           "ingredients": {name: r[name] for name in ATTRIBUTES},
                           "modules": per_workflow[r["workflow"]],
                           "constraints": constraints.get(r["workflow"], [])} for r in rows],
            "implementation": [described[name] for name in modules],
            "tests": tests,
            "formal": {
                "status": statement.get("status", "pending"),
                "symbols": statement.get("symbols", []),
                "hypotheses": statement.get("hypotheses", []),
                "equations": statement.get("equations", []),
                "domain": statement.get("domain", []),
                "notes": statement.get("notes", []),
                "properties": properties,
            },
        }
    unknown = sorted(set(statements) - set(cards))
    if unknown:
        raise SystemExit(f"Statement files without a model: {', '.join(unknown)}")
    return cards


def render(cards):
    files = {f"models/{cid}.json": json.dumps(card, indent=2, ensure_ascii=False) + "\n"
             for cid, card in cards.items()}
    lines = ["id,name,family,first_year,workflows,lean_module,formal_status,equations,"
             "properties_with_status,implementation_modules"]
    for cid, card in sorted(cards.items(), key=lambda kv: (kv[1]["first_source"]["year"] or 9999, kv[0])):
        n_status = sum(1 for p in card["formal"]["properties"] if p["status"] != "unchecked")
        cells = [cid, card["name"], card["family"], str(card["first_source"]["year"] or ""),
                 str(len(card["workflows"])), card["lean_module"], card["formal"]["status"],
                 str(len(card["formal"]["equations"])), str(n_status),
                 ";".join(m["module"] for m in card["implementation"])]
        lines.append(",".join('"' + c.replace('"', '""') + '"' if ("," in c or '"' in c) else c for c in cells))
    files["index.csv"] = "\n".join(lines) + "\n"
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="exit 1 if a card is not current")
    args = parser.parse_args()
    files = render(build())
    stale = [name for name, text in files.items()
             if not (FORMAL / name).exists() or (FORMAL / name).read_text(encoding="utf-8") != text]
    models = FORMAL / "models"
    extra = sorted(f"models/{p.name}" for p in models.glob("*.json") if f"models/{p.name}" not in files) \
        if models.exists() else []
    if args.check:
        if stale or extra:
            print("Not current:", ", ".join(stale + extra))
            return 1
        print(f"{len(files) - 1} cards are current")
        return 0
    models.mkdir(parents=True, exist_ok=True)
    for name in extra:
        (FORMAL / name).unlink()
    for name, text in files.items():
        (FORMAL / name).write_text(text, encoding="utf-8")
    print(f"Wrote {len(files) - 1} cards and index.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
