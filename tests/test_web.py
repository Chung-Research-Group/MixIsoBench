import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from mixture_isotherms import web
from mixture_isotherms.cli import main
from mixture_isotherms.web import FAILED, Session
from mixture_isotherms.workbench import examples

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"
WORKFLOWS = ["EL_free", "DSL_free_aligned", "DSL_free_crossed", "IAST_L", "IAST_DSL", "SIAST_DSL_aligned"]
# One workflow of each model that runs on the bundled synthetic example with its calibration. A form is left
# out if its fastest workflow takes more than about 1 s on one state: RAST with fitted activity coefficients
# other than the one-constant Margules form, Masukawa, Lee lattice, the generalized statistical model, VST with
# Wilson coefficients, the two-dimensional equations of state and the modified IAST. All the entries take about
# 2 to 3 minutes; workbench/scripts/pyodide_check.py runs them.
SMOKE = ["EL_common", "LRC_consistent", "Toth_consistent", "DSL_common_EES", "MREL", "AHEL_uniform",
         "SipsHenry_dry", "Jovanovic_mixture", "HEL_matched_U", "IAST_tabulated", "SIAST_DSL_aligned",
         "RAST_DSL_Margules1_const", "aNRTL_tL_predictive", "HIAS_binomial", "VEMC_T", "Cook_Basmadjian",
         "KidnayMyers", "VST_FH_shared", "multisite_Langmuir", "MR_MSL", "VSM_aNRTL", "Osmotic_BSY", "BET_common",
         "DBET_free_crossed", "Huttig_layerwise", "Jovanovic_multilayer", "Jaroniec_associates", "LV2",
         "dsEL_arithmetic", "SEI_DSL_aligned", "Franses_SPT", "Nitta_mobile"]


def cli_evaluate(session, workflows, states, saturation):
    """The rows of cli.evaluate for the data of a session, with the given saturation fugacities."""
    from mixture_isotherms import cli
    return cli.evaluate(session.curves, session.labels, states, workflows, session.registry, session.available,
                        session.calibration, session.area_ratios, saturation=saturation)


def read(name):
    return (EXAMPLE / name).read_text(encoding="utf-8")


def pure_tables(temperatures):
    """Synthetic pure-component isotherms of two gases at several temperatures: two Langmuir sites, van 't Hoff affinities."""
    sites = {"CO2": ((1.0, 6.0, 30e3), (0.7, 0.14, 20e3)), "CH4": ((1.0, 1.15, 18e3), (0.7, 0.055, 12e3))}
    fugacity = np.geomspace(1e-3, 10.0, 18)
    texts = []
    for gas, parts in sites.items():
        lines = ["material,component,T_K,f_bar,q_mol_kg"]
        for temperature in temperatures:
            loading = sum(q * (b * np.exp(h / 8.314462618 * (1 / temperature - 1 / 300.0))) * fugacity
                          / (1 + (b * np.exp(h / 8.314462618 * (1 / temperature - 1 / 300.0))) * fugacity)
                          for q, b, h in parts)
            lines += [f"test,{gas},{temperature},{f:.10g},{q:.10g}" for f, q in zip(fugacity, loading)]
        texts.append("\n".join(lines) + "\n")
    return texts


class WorkbenchDriver(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.session = Session(read("pure_1.csv"), read("pure_2.csv"), states=read("validation.csv"))
        cls.pressures = np.geomspace(0.05, 5.0, 5)
        cls.y1 = np.linspace(0.1, 0.9, 5)
        cls.session.analyze(WORKFLOWS, 300.0, cls.pressures, cls.y1)
        cls.report = cls.session.report(nrmse_limit=True)

    def test_benchmark_tables_equal_the_cli_files(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            args = ["predict", "--pure-1", str(EXAMPLE / "pure_1.csv"), "--pure-2", str(EXAMPLE / "pure_2.csv"),
                    "--states", str(EXAMPLE / "validation.csv"), "--output", str(folder / "predictions.csv"),
                    "--summary", str(folder / "scores.csv"), "--comparison", str(folder / "comparison.csv")]
            for workflow in WORKFLOWS:
                args += ["--workflow", workflow]
            self.assertEqual(main(args), 0)
            result = self.session.benchmark(WORKFLOWS)
            for name in ("predictions", "scores", "comparison"):
                with self.subTest(table=name):
                    self.assertEqual(result[f"{name}_csv"], (folder / f"{name}.csv").read_text(encoding="utf-8"))
        ranked = {r["workflow"]: r for r in result["ranking"]}
        self.assertEqual(set(ranked), set(WORKFLOWS))
        # The synthetic reference follows aligned-site competition.
        self.assertLess(ranked["DSL_free_aligned"]["mape"]["component_mean"], 1e-4)
        self.assertGreater(ranked["DSL_free_crossed"]["mape_rank"], ranked["DSL_free_aligned"]["mape_rank"])
        json.dumps(result, allow_nan=False)

    def test_info_and_catalog(self):
        info = self.session.info()
        self.assertEqual(info["temperatures"], [300.0])
        self.assertEqual(info["labels"]["component_1"], "CO2")
        self.assertEqual(info["references"], {"q1": 3, "q2": 2, "q_total": 3})
        self.assertEqual(info["state_pressures"], sorted({1.0, 2.0, 3.0, 5.0} & set(info["state_pressures"])))
        self.assertEqual(len(info["state_pressures"]), len({s["P_bar_abs"] for s in self.session.states}))
        # The compositions of the binary states between the pure gases: the page adds them to the grid if they are few.
        self.assertEqual(info["state_compositions"], sorted({s["y1"] for s in self.session.states if 0 < s["y1"] < 1}))
        catalog = {row["workflow"]: row for row in self.session.catalog()}
        self.assertEqual(len(catalog), 115)
        margules = [row for row in catalog.values() if "Margules" in row["activity_label"]]
        self.assertEqual({row["row"] for row in margules}, {"55", "62", "68", "69", "70"})
        self.assertTrue(all(row["binary"] and not row["pure_preset"] for row in margules))
        self.assertEqual(catalog["Wilkins_selected"]["missing"], [])
        self.assertTrue(catalog["Wilkins_selected"]["pure_preset"])
        self.assertEqual(catalog["RAST_T"]["missing"], ["binary calibration"])
        # Workflows whose other inputs only the command line tool takes.
        self.assertEqual(sorted(key for key, row in catalog.items() if row["other"]),
                         ["RAST_DSL_SPD", "RAST_DSL_SPD_aNRTL", "RAST_T_Sochard_UNIQUAC", "gBET_VLE"])
        self.assertEqual(catalog["Nitta_heterogeneous"]["missing"], ["temperature-specific model parameters"])
        self.assertEqual(catalog["CAMT_GM"]["missing"], ["a shared site capacity"])
        self.assertFalse(catalog["IAST_L"]["other"])
        # Each workflow names the paper that first gave its mixture model.
        self.assertEqual(catalog["EL_free"]["origin"], {"url": "https://doi.org/10.1021/ja01353a013", "year": "1931",
                                                        "authors": "Markham & Benton", "role": "Gas-mixture equation"})
        self.assertTrue(all(row["origin"]["url"].startswith("https://") for row in catalog.values()))
        self.assertEqual(catalog["Chen_gL"]["missing"], ["binary calibration", "area ratios"])
        self.assertEqual(catalog["IAST_L"]["missing"], [])

    def test_wilkins_surfaces_retain_decision_and_unresolved_pairings(self):
        selection = "Wilkins_selected"
        components = [{"name": gas, "isotherm_type": "I", "fit_stage": "dual_ok"} for gas in ("CO2", "CH4")]
        record = {"workflow": selection, "T_K": 300, "parameters": {"components": components}}
        envelope = {"material": "synthetic", "components": ["CO2", "CH4"], "conditions": [record]}
        pure = (read("pure_1.csv"), read("pure_2.csv"))
        grid = ([0.5, 1.], [0.3, 0.7])
        pending = Session(*pure, model_inputs=envelope)
        pending.analyze([selection], 300., *grid)
        report = pending.report()
        self.assertEqual(report["wilkins_choice"]["wilkins_pure_basis"], "user_assessed")
        self.assertIsNone(report["representative"])
        self.assertFalse(report["forms"])
        row = next(csv.DictReader(io.StringIO(pending.surface_csv(selection))))
        self.assertEqual(row["status"], "selection_pending")
        self.assertEqual(row["q1_mol_kg"], "")
        candidates = json.loads(row["wilkins_candidates"])
        self.assertEqual(set(candidates), {"PP", "PN"})
        self.assertAlmostEqual(float(row["wilkins_q1_min_mol_kg"]), min(q[0] for q in candidates.values()))
        record["parameters"].update(evidence="expected", coadsorption="near_ideal")
        decided = Session(*pure, model_inputs=envelope)
        decided.analyze(["IAST_L"], 300., *grid)
        fixed = decided.report()
        decided.analyze(["IAST_L", selection], 300., *grid)
        result = decided.report()
        self.assertEqual(result["wilkins_choice"]["wilkins_pairing"], "PP")
        self.assertEqual(result["forms"], fixed["forms"])
        self.assertEqual(result["representative"], fixed["representative"])
        self.assertEqual(result["consensus"]["q1"], fixed["consensus"]["q1"])
        self.assertEqual(result["limit"], fixed["limit"])
        scored = next(csv.DictReader(io.StringIO(decided.surface_csv(selection))))
        self.assertAlmostEqual(float(scored["q1_mol_kg"]), candidates["PP"][0])
        record["parameters"]["evidence"] = "observed"
        observed = Session(*pure, model_inputs=envelope)
        entry = next(r for r in observed.catalog() if r["workflow"] == selection)
        self.assertFalse(entry["pure_preset"])
        self.assertFalse(entry["missing"])

    def test_surfaces_and_pure_limits(self):
        report = self.report
        json.dumps(report, allow_nan=False)
        self.assertEqual(report["workflows"], WORKFLOWS)
        q1 = np.array(report["q1"], dtype=float)
        self.assertEqual(q1.shape, (len(WORKFLOWS), 5, 5))
        self.assertTrue(np.isfinite(q1).all() and (q1 > 0).all())
        # A surface node equals the CLI prediction at that state.
        aligned = WORKFLOWS.index("DSL_free_aligned")
        _, rows = self.session.evaluate(["DSL_free_aligned"], [
            {"state_id": "x", "T_K": 300.0, "P_bar_abs": float(self.pressures[3]), "y1": float(self.y1[1])}])
        self.assertAlmostEqual(q1[aligned, 3, 1], rows[0]["q1_pred_mol_kg"], places=12)
        table = {row["workflow"]: row for row in report["table"]}
        self.assertLess(table["DSL_free_aligned"]["nrmse_mean"], 1e-4)       # the data are a dual-site Langmuir
        self.assertGreater(table["EL_free"]["nrmse_mean"], 2.0)
        pure = report["pure"][0]
        self.assertEqual(len(pure["curve"][aligned]), len(pure["curve_f"]))
        np.testing.assert_allclose(pure["at_data"][aligned], pure["q"], rtol=1e-6)

    def test_screen_and_consensus(self):
        report = self.report
        table = {row["workflow"]: row for row in report["table"]}
        self.assertFalse(table["EL_free"]["retained"])
        self.assertIn("NRMSE", table["EL_free"]["reasons"][0])
        self.assertFalse(table["IAST_L"]["retained"])
        retained = [wf for wf, row in table.items() if row["retained"]]
        self.assertEqual(retained, ["DSL_free_aligned", "DSL_free_crossed", "IAST_DSL", "SIAST_DSL_aligned"])
        # One vote per model: EDSL (two workflows), IAST and SIAST.
        self.assertEqual({form: len(members) for form, members in report["forms"].items()},
                         {"Extended dual-site Langmuir (EDSL)": 2, "Ideal adsorbed solution theory (IAST)": 1,
                          "Segregated IAST (SIAST)": 1})
        consensus = np.array(report["consensus"]["q1"])
        low, high = np.array(report["consensus"]["low"])[0], np.array(report["consensus"]["high"])[0]
        self.assertTrue(((consensus >= low - 1e-12) & (consensus <= high + 1e-12)).all())
        self.assertIn(report["representative"], retained)
        self.assertEqual(table[report["representative"]]["distance"],
                         min(table[wf]["distance"] for wf in retained))
        self.assertTrue((np.array(report["consensus"]["spread"]) >= 0).all())
        suggestions = report["suggestions"]
        self.assertEqual(len(suggestions), 6)
        self.assertEqual(len({(s["P"], s["y1"]) for s in suggestions}), 6)
        self.assertGreaterEqual(len({s["y1"] for s in suggestions}), 3)       # spread over composition

    def test_pure_fit_limit_is_off_by_default(self):
        # The NRMSE of the pure-component fit is reported, but it excludes a workflow only with nrmse_limit.
        report = self.session.report()
        self.assertFalse(report["nrmse_limit"])
        table = {row["workflow"]: row for row in report["table"]}
        self.assertGreater(table["EL_free"]["nrmse_mean"], 2.0)
        self.assertTrue(table["EL_free"]["retained"])
        self.assertFalse(any("NRMSE" in reason for row in report["table"] for reason in row["reasons"]))
        self.assertAlmostEqual(report["limit"], self.report["limit"])
        self.assertIn("Extended Langmuir", report["forms"])

    def test_calibrated_consensus(self):
        # The synthetic binary states come from the aligned dual-site Langmuir equation. With a very small
        # uncertainty the aligned dual-site workflows get the weight: in DSL_free_aligned and SIAST_DSL_aligned
        # each site has one capacity for both gases, so they give the loadings of the equation of the data.
        # IAST_DSL differs by 0.1 to 0.2% and keeps a weight at an uncertainty of 1%.
        self.assertGreater(next(row["weight"] for row in self.session.report(uncertainty=(1.0, 1.0))["calibrated"]
                                ["workflows"] if row["workflow"] == "IAST_DSL"), 0.1)
        report = self.session.report(uncertainty=(0.01, 0.01))
        cal = report["calibrated"]
        self.assertEqual([s["state_id"] for s in cal["states"]], ["check-1", "check-2", "check-3", "check-4"])
        weights = [row["weight"] for row in cal["workflows"]]
        self.assertAlmostEqual(sum(weights), 1.0)
        self.assertEqual(weights, sorted(weights, reverse=True))
        top = {row["workflow"] for row in cal["workflows"] if row["weight"] > 1e-6}
        self.assertEqual(top, {"DSL_free_aligned", "SIAST_DSL_aligned"})
        self.assertAlmostEqual(sum(row["weight"] for row in cal["forms"]), 1.0)
        for row in cal["workflows"][:2]:
            self.assertLess(max(row["error"]), 1e-3)
        q, low, high = (np.array(cal[key], dtype=float) for key in ("q1", "low", "high"))
        self.assertTrue((q > 0).all())
        self.assertTrue(((low[0] <= q * (1 + 1e-9)) & (q <= high[0] * (1 + 1e-9))).all())
        self.assertIn(cal["representative"], top)
        # Each leave-one-out prediction uses the other states; the error at the left-out state is small here.
        self.assertLess(cal["leave_one_out"][0], 0.1)
        # A large uncertainty gives the prior: one vote per form, shared by the workflows of the form.
        flat = self.session.report(uncertainty=(1e6, 1e6))["calibrated"]
        forms = {row["form"]: row["weight"] for row in flat["forms"]}
        self.assertTrue(np.allclose(list(forms.values()), 1 / len(report["forms"]), atol=1e-6))
        # One state only: no leave-one-out error.
        one = self.session.report(binary_states=["check-1"])["calibrated"]
        self.assertEqual(len(one["states"]), 1)
        self.assertEqual(one["leave_one_out"], [None, None])
        self.assertIsNone(self.session.report(binary_states=["none"])["calibrated"])
        rows = list(csv.DictReader(io.StringIO(self.session.surface_csv(calibrated=True, uncertainty=(0.01, 0.01)))))
        self.assertEqual({row["source"] for row in rows}, {"calibrated consensus"})
        self.assertAlmostEqual(float(rows[0]["q1_mol_kg"]), cal["q1"][0][0])
        with self.assertRaises(ValueError):
            self.session.report(uncertainty=(0.0, 1.0))
        # Without measured binary states there is no calibrated consensus.
        plain = Session(read("pure_1.csv"), read("pure_2.csv"))
        plain.analyze(["IAST_L", "DSL_free_aligned"], 300.0, self.pressures, self.y1)
        self.assertIsNone(plain.report()["calibrated"])

    def test_consensus_selectivity(self):
        # The vote of the loadings, applied to log S of each workflow: the median over the workflows of a form,
        # then the median over the forms. The band is the 16th to 84th percentile of the model medians.
        r = self.report
        sel = {key: np.array(r["consensus"]["selectivity"][key], dtype=float) for key in ("S", "low", "high")}
        y = np.array(r["y1"])
        index = {wf: n for n, wf in enumerate(r["workflows"])}
        q = np.array([r["q1"], r["q2"]], dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            log_s = np.log((q[0] / q[1]) / (y / (1 - y)))
        by_form = np.array([np.median(log_s[[index[wf] for wf in members]], axis=0) for members in r["forms"].values()])
        inner = (y > 0) & (y < 1)
        np.testing.assert_allclose(sel["S"][:, inner], np.exp(np.median(by_form, axis=0))[:, inner], rtol=1e-12)
        np.testing.assert_allclose(sel["low"][:, inner], np.exp(np.percentile(by_form, 16, axis=0))[:, inner], rtol=1e-12)
        self.assertTrue(np.isnan(sel["S"][:, ~inner]).all())
        self.assertTrue(((sel["low"] <= sel["S"] * (1 + 1e-12)) & (sel["S"] <= sel["high"] * (1 + 1e-12)))[:, inner].all())
        # At the measured binary states: the same vote, and the measured selectivity.
        states = r["consensus"]["at_states"]
        self.assertEqual([s["state_id"] for s in states], ["check-1", "check-2", "check-3", "check-4"])
        # check-3 has a reference loading of gas 1 only and check-4 only the total: neither has a measured selectivity.
        self.assertEqual([s["S_ref"] is None for s in states], [False, False, True, True])
        for s in states:
            if s["S_ref"] is not None:
                self.assertAlmostEqual(s["S_ref"], s["q1_ref"] / s["q2_ref"] / (s["y1"] / (1 - s["y1"])))
            self.assertLessEqual(s["S_range"][0], s["S"] * (1 + 1e-12))
            self.assertLessEqual(s["S"], s["S_range"][1] * (1 + 1e-12))
        # Extended Langmuir with a common capacity has S = b1/b2 at every state. With one form the band has no width.
        session = Session(read("pure_1.csv"), read("pure_2.csv"))
        session.analyze(["EL_common"], 300.0, self.pressures, self.y1)
        one = session.report()["consensus"]["selectivity"]
        s = np.array(one["S"], dtype=float)[:, inner]
        self.assertLess(s.max() / s.min() - 1, 1e-9)
        np.testing.assert_allclose(np.array(one["low"], dtype=float)[:, inner], s, rtol=1e-12)
        np.testing.assert_allclose(np.array(one["high"], dtype=float)[:, inner], s, rtol=1e-12)
        # The calibrated selectivity: the weights of the loadings, applied to log S. The two aligned dual-site
        # workflows have the equation of the synthetic data, so the left-out selectivity is close to the data.
        cal = self.session.report(uncertainty=(0.01, 0.01))["calibrated"]
        cs = {key: np.array(cal["selectivity"][key], dtype=float) for key in ("S", "low", "high")}
        self.assertTrue(((cs["low"] <= cs["S"] * (1 + 1e-9)) & (cs["S"] <= cs["high"] * (1 + 1e-9)))[:, inner].all())
        self.assertLess(cal["leave_one_out_selectivity"], 0.1)
        self.assertEqual(len(cal["held_out_selectivity"]), 4)
        rows = list(csv.DictReader(io.StringIO(self.session.surface_csv(calibrated=True, uncertainty=(0.01, 0.01)))))
        j = int(np.flatnonzero(inner)[0])
        row = next(row for row in rows if abs(float(row["y1"]) - y[j]) < 1e-12)
        self.assertAlmostEqual(float(row["selectivity"]), cs["S"][0, j])
        self.assertAlmostEqual(float(row["selectivity_low"]), cs["low"][0, j])

    def test_iast_with_the_band(self):
        # Each IAST workflow of the analysis against the consensus band of the selectivity: the counts add up to the
        # grid points with values, the selectivity is that of the workflow, and IAST_DSL is shown first.
        r = self.report
        iast = r["iast"]
        self.assertEqual(iast["default"], "IAST_DSL")
        self.assertEqual([w["workflow"] for w in iast["workflows"]], ["IAST_L", "IAST_DSL"])
        y = np.array(r["y1"])
        sel = {key: np.array(r["consensus"]["selectivity"][key], dtype=float) for key in ("S", "low", "high")}
        factor = sel["high"] / sel["low"]
        self.assertAlmostEqual(iast["band_factor"]["median"], float(np.nanmedian(factor)))
        self.assertAlmostEqual(iast["band_factor"]["max"], float(np.nanmax(factor)))
        for entry in iast["workflows"]:
            w = r["workflows"].index(entry["workflow"])
            q = np.array([r["q1"][w], r["q2"][w]], dtype=float)
            s = np.array(entry["S"], dtype=float)
            np.testing.assert_allclose(s, (q[0] / q[1]) / (y / (1 - y)), rtol=1e-12)
            use = np.isfinite(s) & np.isfinite(sel["low"])
            self.assertEqual(entry["n"], int(use.sum()))
            self.assertEqual(entry["inside"] + entry["above"] + entry["below"], entry["n"])
            self.assertEqual(entry["above"], int((s[use] > sel["high"][use] * (1 + 1e-12)).sum()))
            self.assertAlmostEqual(entry["ratio_median"], float(np.median((s / sel["S"])[use])))
            # At the measured binary data points: the selectivity of the workflow and the mean |ln| error of the
            # workflow and of the consensus at the data points with a measured selectivity.
            at = [state for state in entry["at_states"] if state["S_ref"] is not None]
            self.assertEqual(len(at), 2)
            consensus = {state["state_id"]: state["S"] for state in r["consensus"]["at_states"]}
            self.assertAlmostEqual(entry["error_ln"], float(np.mean([abs(np.log(t["S"] / t["S_ref"])) for t in at])))
            self.assertAlmostEqual(entry["error_ln_consensus"],
                                   float(np.mean([abs(np.log(consensus[t["state_id"]] / t["S_ref"])) for t in at])))
        # The data of the synthetic example are dual-site Langmuir: IAST_DSL is closer to them than IAST_L.
        error = {entry["workflow"]: entry["error_ln"] for entry in iast["workflows"]}
        self.assertLess(error["IAST_DSL"], error["IAST_L"])
        # The table: one row per grid point, the position against the band, and the default workflow.
        rows = list(csv.DictReader(io.StringIO(self.session.iast_band_csv(nrmse_limit=True))))
        self.assertEqual(len(rows), len(r["P"]) * len(r["y1"]))
        self.assertEqual({row["workflow"] for row in rows}, {"IAST_DSL"})
        entry = iast["workflows"][1]
        self.assertEqual(sum(row["position"] == "inside" for row in rows), entry["inside"])
        self.assertEqual(sum(row["position"] == "above" for row in rows), entry["above"])
        other = list(csv.DictReader(io.StringIO(self.session.iast_band_csv("IAST_L", nrmse_limit=True))))
        self.assertEqual({row["workflow"] for row in other}, {"IAST_L"})
        with self.assertRaises(ValueError):
            self.session.iast_band_csv("EL_free")
        # Without an IAST workflow there is nothing to show.
        session = Session(read("pure_1.csv"), read("pure_2.csv"))
        session.analyze(["EL_free"], 300.0, self.pressures, self.y1)
        self.assertEqual(session.report()["iast"]["workflows"], [])
        self.assertIsNone(session.report()["iast"]["default"])

    def test_tabulated_pure_inputs_do_not_set_the_pure_fit_limit(self):
        # Cook_Basmadjian and the tabulated control reproduce the pure-component tables: their NRMSE of the pure-component fit is zero.
        # The limit comes from the best workflow that fits an equation to the pure-component data.
        session = Session(read("pure_1.csv"), read("pure_2.csv"))
        fitted, tabulated = ["EL_free", "IAST_L"], ["Cook_Basmadjian", "IAST_tabulated"]
        session.analyze(fitted + tabulated, 300.0, self.pressures, self.y1)
        report = session.report(floor=0.0, nrmse_limit=True)
        table = {row["workflow"]: row for row in report["table"]}
        langmuir = min(table[wf]["nrmse_mean"] for wf in fitted)
        self.assertGreater(langmuir, 0.1)
        for wf in tabulated:
            self.assertLess(table[wf]["nrmse_mean"], 1e-6)
        self.assertAlmostEqual(report["best_nrmse"], langmuir)
        self.assertAlmostEqual(report["limit"], 2 * langmuir)
        self.assertTrue(all(table[wf]["retained"] for wf in fitted))
        self.assertFalse(any("NRMSE" in reason for wf in tabulated for reason in table[wf]["reasons"]))
        # Without a fitted workflow the tabulated ones are the only reference.
        session.analyze(tabulated, 300.0, self.pressures, self.y1)
        alone = session.report(floor=0.5, nrmse_limit=True)
        self.assertLess(alone["best_nrmse"], 1e-6)
        self.assertEqual(alone["limit"], 0.5)

    def test_workflow_without_a_value_on_the_grid_is_not_retained(self):
        # With the CH4 table cut at 1 bar, Cook_Basmadjian needs CH4 loadings above the table at 10 to 50 bar.
        # It gives no value at any grid point, so it is not retained and does not enter the consensus.
        rows = read("pure_2.csv").splitlines()
        short = "\n".join(rows[:1] + [r for r in rows[1:] if float(r.split(",")[3]) <= 1.0]) + "\n"
        session = Session(read("pure_1.csv"), short)
        session.analyze(["EL_free", "Cook_Basmadjian"], 300.0, np.geomspace(10.0, 50.0, 4), np.linspace(0.2, 0.8, 4))
        report = session.report()
        table = {row["workflow"]: row for row in report["table"]}
        self.assertTrue(table["EL_free"]["retained"])
        self.assertFalse(table["Cook_Basmadjian"]["retained"])
        self.assertTrue(table["Cook_Basmadjian"]["reasons"][0].startswith("no value at any grid point"))
        self.assertNotIn("Cook–Basmadjian correlation", report["forms"])

    def test_manual_choice_and_limit_change_the_retained_set(self):
        wide = self.session.report(floor=10.0)
        self.assertTrue(all(row["retained"] for row in wide["table"]))
        forced = self.session.report(overrides={"EL_free": True, "IAST_DSL": False}, nrmse_limit=True)
        table = {row["workflow"]: row for row in forced["table"]}
        self.assertTrue(table["EL_free"]["retained"] and table["EL_free"]["overridden"])
        self.assertFalse(table["IAST_DSL"]["retained"])
        self.assertIn("Extended Langmuir", forced["forms"])

    def test_exports(self):
        lines = self.session.surface_csv().strip().splitlines()
        self.assertEqual(lines[0], "material,component_1,component_2,T_K,P_bar_abs,y1,f1_bar,f2_bar,source,"
                                   "q1_mol_kg,q2_mol_kg,q1_low_mol_kg,q1_high_mol_kg,q2_low_mol_kg,q2_high_mol_kg,"
                                   "selectivity,selectivity_low,selectivity_high,status")
        self.assertEqual(len(lines), 1 + 25)
        self.assertIn(",consensus,", lines[1])
        one = self.session.surface_csv("IAST_DSL").strip().splitlines()
        self.assertTrue(one[1].endswith(",ok"))
        # A workflow row has its own selectivity and no band; a pure-gas row (y1 = 0 or 1) has no selectivity.
        rows = list(csv.DictReader(io.StringIO(self.session.surface_csv("IAST_DSL"))))
        for row in rows:
            y, q1, q2 = float(row["y1"]), float(row["q1_mol_kg"]), float(row["q2_mol_kg"])
            if 0 < y < 1:
                self.assertAlmostEqual(float(row["selectivity"]), q1 / q2 / (y / (1 - y)), places=9)
            else:
                self.assertEqual(row["selectivity"], "")
            self.assertEqual((row["selectivity_low"], row["selectivity_high"]), ("", ""))
            self.assertEqual(row["q1_low_mol_kg"], "")
        # The consensus rows have the band of each loading: the 16th and 84th percentile of the model medians.
        cons = list(csv.DictReader(io.StringIO(self.session.surface_csv(nrmse_limit=True))))
        low, high = np.array(self.report["consensus"]["low"], dtype=float), np.array(self.report["consensus"]["high"], dtype=float)
        self.assertAlmostEqual(float(cons[0]["q2_low_mol_kg"]), low[1][0][0])
        self.assertAlmostEqual(float(cons[0]["q1_high_mol_kg"]), high[0][0][0])
        for row in cons:
            self.assertLessEqual(float(row["q1_low_mol_kg"]), float(row["q1_mol_kg"]) * (1 + 1e-12))
            self.assertLessEqual(float(row["q1_mol_kg"]), float(row["q1_high_mol_kg"]) * (1 + 1e-12))
        # All workflows in one table: one row for each workflow and grid state, with the screening result and the selectivity.
        every = list(csv.DictReader(io.StringIO(self.session.surfaces_csv(nrmse_limit=True))))
        r = self.report
        self.assertEqual(len(every), len(r["workflows"]) * len(r["P"]) * len(r["y1"]))
        retained = {row["workflow"]: row["retained"] for row in r["table"]}
        self.assertTrue(all(row["retained"] == str(retained[row["workflow"]]) for row in every))
        w = r["workflows"].index("IAST_DSL")
        first = next(row for row in every if row["workflow"] == "IAST_DSL")
        self.assertAlmostEqual(float(first["q1_mol_kg"]), r["q1"][w][0][0])
        # The fitted parameters: a pure DSL fit of each gas for IAST_DSL, with its fugacity range.
        fits = json.loads(self.session.parameters_json())["fits"]
        dsl = next(f for f in fits if f["workflow"] == "IAST_DSL")
        self.assertEqual([p["equation"] for p in dsl["parameters"]["fitted"]], ["dsl", "dsl"])
        self.assertEqual(len(dsl["parameters"]["fitted"][0]["parameters"]), 4)
        self.assertEqual(dsl["pure_T_K"], [300.0, 300.0])
        self.assertEqual({f["workflow"] for f in fits}, {wf for wf in r["workflows"]})
        with self.assertRaises(ValueError):
            self.session.surface_csv("LV2")
        states = self.session.suggestions_csv(self.report["suggestions"]).strip().splitlines()
        self.assertEqual(states[0].split(",")[-2:], ["q1_ref_mol_kg", "q2_ref_mol_kg"])
        # The table loads as a states file once the references are filled in.
        filled = "\n".join([states[0]] + [line[:-2] + ",0.5,0.1" for line in states[1:]]) + "\n"
        again = Session(read("pure_1.csv"), read("pure_2.csv"), states=filled)
        self.assertEqual(again.info()["references"]["q2"], 6)

    def test_unstable_or_failing_workflow_is_excluded(self):
        session = Session(read("pure_1.csv"), read("pure_2.csv"))

        def decreasing(key, pure, calibration=None):      # loading falls as its own fugacity rises
            return lambda f: (1.0 / (1.0 + f[0]) if f[0] > 0 else 0.0, f[1] / (1.0 + f[1]), False)

        def failing(key, pure, calibration=None):
            def predict(f):
                if f[0] > 1.0:
                    raise ValueError("no solution")
                return f[0] / (1 + f[0]), f[1] / (1 + f[1]), False
            return predict

        session.available = {**session.available, "EL_free": SimpleNamespace(train=decreasing),
                             "EL_common": SimpleNamespace(train=failing)}
        session.analyze(["EL_free", "EL_common", "IAST_DSL"], 300.0, self.pressures, self.y1)
        report = session.report(floor=1e6)
        table = {row["workflow"]: row for row in report["table"]}
        self.assertGreater(table["EL_free"]["n_negative"], 0)
        self.assertIn("negative eigenvalue", "; ".join(table["EL_free"]["reasons"]))
        self.assertGreater(table["EL_common"]["n_failed"], 0)
        self.assertIn("no valid prediction", table["EL_common"]["reasons"][0])
        self.assertTrue((np.array(report["status"])[1] == FAILED).any())
        self.assertEqual(table["IAST_DSL"]["n_negative"], 0)
        self.assertEqual(report["representative"], "IAST_DSL")

    def test_defect_in_one_workflow_does_not_stop_the_others(self):
        # An error that the CLI does not expect (a defect) gives failed rows with its message.
        # The other workflows continue, and a fit that failed is not repeated at each state.
        session = Session(read("pure_1.csv"), read("pure_2.csv"), states=read("validation.csv"))
        fits = []

        def broken_fit(key, pure, calibration=None):
            fits.append(key)
            raise TypeError("broken fit")

        def broken_prediction(key, pure, calibration=None):
            def predict(f):
                if f[0] > 0.5:
                    raise AttributeError("broken prediction")
                return f[0] / (1 + f[0]), f[1] / (1 + f[1]), False
            return predict

        session.available = {**session.available, "EL_free": SimpleNamespace(train=broken_fit),
                             "EL_common": SimpleNamespace(train=broken_prediction)}
        session.analyze(["EL_free", "EL_common", "IAST_DSL"], 300.0, self.pressures, self.y1)
        self.assertEqual(fits, ["EL_free"])
        table = {row["workflow"]: row for row in session.report(floor=1e6)["table"]}
        self.assertRegex(table["EL_free"]["reasons"][0], r"^fit_failed: TypeError: broken fit \(\w+\.py line \d+\)$")
        self.assertTrue(0 < table["EL_common"]["n_failed"] < table["EL_common"]["n_states"])
        self.assertIn("prediction_failed: AttributeError: broken prediction", table["EL_common"]["reasons"][0])
        self.assertTrue(table["IAST_DSL"]["retained"])
        _, rows = session.evaluate(["EL_free", "IAST_DSL"], session.states)
        self.assertEqual([row["workflow"] for row in rows], ["EL_free", "IAST_DSL"] * len(session.states))
        self.assertEqual({row["status"] for row in rows[::2]}, {"fit_failed"})
        self.assertEqual({row["status"] for row in rows[1::2]}, {"ok"})
        # A defect outside the rows also comes back as one line, with its place.
        web.call("open", json.dumps({"pure_1": read("pure_1.csv"), "pure_2": read("pure_2.csv")}))
        with contextlib.redirect_stderr(io.StringIO()) as stderr:
            answer = json.loads(web.call("analyze", json.dumps({"temperature": 300})))
        self.assertRegex(answer["error"], r"^KeyError: 'workflows' \(web\.py line \d+\)$")
        self.assertIn("Traceback", stderr.getvalue())

    def test_several_temperatures(self):
        temperatures = [280.0, 300.0, 320.0]
        session = Session(*pure_tables(temperatures))
        self.assertEqual(session.temperatures(), temperatures)
        workflows = ["EL_free", "DSL_free_aligned", "IAST_L", "IAST_DSL", "BET_free"]
        seen = []
        session.analyze(workflows, [320.0, 280.0, 300.0, 280.0], self.pressures, self.y1,
                        progress=lambda done, total, label: seen.append((done, total, label)))
        self.assertEqual(seen[0], (0, 1000, "EL_free at 320 K"))
        self.assertEqual(seen[-1][:2], (1000, 1000))
        self.assertTrue(all(a[0] <= b[0] for a, b in zip(seen, seen[1:])))
        out = session.reports(floor=1.0, nrmse_limit=True)
        self.assertEqual(out["temperatures"], temperatures)
        self.assertEqual([r["temperature"] for r in out["reports"]], temperatures)
        self.assertEqual(session.report()["temperature"], 320.0)          # the first temperature of the call
        self.assertEqual(session.report(temperature=300.0, nrmse_limit=True), out["reports"][1])
        # One state, three temperatures. The loading of the strongly adsorbed gas and the total loading decrease
        # with temperature. The loading of the weakly adsorbed gas can increase, because the other gas leaves sites.
        w = workflows.index("DSL_free_aligned")
        first = [r["q1"][w][2][2] for r in out["reports"]]
        total = [r["q1"][w][2][2] + r["q2"][w][2][2] for r in out["reports"]]
        for values in (first, total):
            self.assertGreater(values[0], values[1])
            self.assertGreater(values[1], values[2])
        # Each temperature has its own fits: the aligned dual-site form generated the data, so it fits all three.
        for r in out["reports"]:
            self.assertLess(r["table"][w]["nrmse_mean"], 0.05)
        across = out["across"]
        self.assertEqual([row["workflow"] for row in across["workflows"]], workflows)
        row = across["workflows"][w]
        self.assertEqual(row["retained"], [True, True, True])
        self.assertEqual(row["n_retained"], 3)
        self.assertAlmostEqual(row["distance_mean"], sum(row["distance"]) / 3)
        self.assertEqual(across["n_everywhere"], sum(r["n_retained"] == 3 for r in across["workflows"]))
        self.assertIn(across["representative"], [r["workflow"] for r in across["workflows"] if r["n_retained"] == 3])
        single = [r for r in across["workflows"] if r["workflow"] == "EL_free"][0]
        self.assertEqual(single["retained"], [False, False, False])       # one Langmuir site cannot fit two
        # Exports
        n = len(self.pressures) * len(self.y1)
        self.assertEqual(len(session.surface_csv("IAST_DSL").splitlines()), 1 + 3 * n)
        table = session.surface_csv("IAST_DSL", temperature=300.0).splitlines()
        self.assertEqual(len(table), 1 + n)
        self.assertTrue(all(",300.0," in line for line in table[1:]))
        self.assertIn(",280.0,", session.suggestions_csv(out["reports"][0]["suggestions"], temperature=280.0))
        with self.assertRaisesRegex(ValueError, "no temperature 290"):
            session.report(temperature=290.0)
        with self.assertRaisesRegex(ValueError, "290"):
            session.analyze(workflows, [280.0, 290.0], self.pressures, self.y1)

    def test_input_errors(self):
        with self.assertRaisesRegex(ValueError, r"^pure_2\.csv: missing columns"):
            Session(read("pure_1.csv"), "T_K,f_bar\n300,1\n")
        with self.assertRaisesRegex(ValueError, "Area ratios"):
            Session(read("pure_1.csv"), read("pure_2.csv"), area_ratios=(1.0, -1.0))
        with self.assertRaisesRegex(ValueError, "grid"):
            self.session.analyze(WORKFLOWS, 300.0, [1.0, 0.5], [0.1, 0.9])
        with self.assertRaisesRegex(ValueError, "310"):
            self.session.analyze(WORKFLOWS, 310.0, [0.5, 1.0], [0.1, 0.9])

    def test_saturation_fugacity_reaches_the_bet_workflows(self):
        # The CO2 data reach 80 bar. A saturation fugacity of 120 bar for CO2 holds its BET multilayer constant.
        table = "T_K,component,f_sat_bar\n300,CO2,120\n"
        session = Session(read("pure_1.csv"), read("pure_2.csv"), states=read("validation.csv"), saturation=table)
        self.assertEqual(session.info()["saturation"], [{"300.0": 120.0}, {}])
        states = session.states[:3]
        _, rows = session.evaluate(["BET_free", "EL_free"], states)
        labels = dict(session.labels)
        expected = list(cli_evaluate(session, ["BET_free", "EL_free"], states, ({300.0: 120.0}, {})))
        for got, want in zip(rows, expected):
            with self.subTest(workflow=got["workflow"], state=got["state_id"]):
                self.assertEqual(got["status"], want["status"])
                self.assertEqual(got["q1_pred_mol_kg"], want["q1_pred_mol_kg"])
        plain = Session(read("pure_1.csv"), read("pure_2.csv"), states=read("validation.csv"))
        _, before = plain.evaluate(["BET_free"], states)
        after = [r for r in rows if r["workflow"] == "BET_free"]
        self.assertNotEqual([r["q1_pred_mol_kg"] for r in before], [r["q1_pred_mol_kg"] for r in after])
        self.assertEqual([r["q1_pred_mol_kg"] for r in plain.evaluate(["EL_free"], states)[1]],
                         [r["q1_pred_mol_kg"] for r in rows if r["workflow"] == "EL_free"])
        self.assertEqual(labels, session.labels)

    def test_saturation_fugacity_errors(self):
        with self.assertRaisesRegex(ValueError, "^Saturation fugacity: .*component"):
            Session(read("pure_1.csv"), read("pure_2.csv"), saturation="T_K,component,f_sat_bar\n300,Xe,10\n")
        with self.assertRaisesRegex(ValueError, "^Saturation fugacity: .*heat fit"):
            Session(*pure_tables((280.0, 300.0)), temperature_fit="heat", saturation="T_K,component,f_sat_bar\n300,1,50\n")
        self.assertIsNone(Session(read("pure_1.csv"), read("pure_2.csv"), saturation="  ").info()["saturation"])
        opened = json.loads(web.call("open", json.dumps({"pure_1": read("pure_1.csv"), "pure_2": read("pure_2.csv"),
                                                         "saturation": "T_K,component,f_sat_bar\n300,2,500\n"})))
        self.assertEqual(opened["info"]["saturation"], [{}, {"300.0": 500.0}])

    def test_json_bridge(self):
        opened = json.loads(web.call("open", json.dumps({"pure_1": read("pure_1.csv"), "pure_2": read("pure_2.csv"),
                                                         "calibration": read("calibration.csv")})))
        self.assertEqual(opened["info"]["calibration"], {"300.0": 10})
        self.assertEqual(json.loads(web.call("report")), {"error": "Run the analysis first"})
        seen = []
        result = json.loads(web.call("analyze", json.dumps({
            "workflows": ["IAST_L", "RAST_DSL"], "temperature": 300, "pressures": [0.1, 1.0, 3.0],
            "y1": [0.2, 0.5, 0.8], "screening": {"floor": 10}}), lambda done, total, label: seen.append((done, total, label))))
        self.assertEqual(result["temperatures"], [300.0])
        self.assertEqual(result["reports"][0]["workflows"], ["IAST_L", "RAST_DSL"])
        self.assertEqual(json.loads(web.call("report", json.dumps({"floor": 10}))), result)
        self.assertEqual(seen[0][2], "IAST_L")
        self.assertEqual(seen[-1][0], seen[-1][1])
        self.assertIn("text", json.loads(web.call("surface_csv", json.dumps({"workflow": "RAST_DSL"}))))
        # The page sends all its screening settings. The table of all workflows uses only the screening limits.
        screening = {"floor": 10, "factor": 2, "nrmse_limit": False, "overrides": {}, "uncertainty": [10, 10]}
        every = json.loads(web.call("surfaces_csv", json.dumps({"temperature": 300, "screening": screening})))
        self.assertEqual(len(every["text"].strip().splitlines()), 1 + 2 * 9)
        self.assertIn("IAST_L", json.loads(web.call("parameters_json"))["text"])
        # The IAST table with the band: IAST_L is the only IAST workflow of this analysis.
        iast = json.loads(web.call("iast_band_csv", json.dumps({"temperature": 300, "screening": screening})))
        self.assertEqual(len(iast["text"].strip().splitlines()), 1 + 9)
        self.assertIn(",IAST_L,", iast["text"])
        self.assertIn("error", json.loads(web.call("open", json.dumps({"pure_1": "x", "pure_2": "y"}))))
        self.assertIn("error", json.loads(web.call("nothing")))

    def test_time_sliced_bridge_equals_one_call(self):
        opened = json.dumps({"pure_1": read("pure_1.csv"), "pure_2": read("pure_2.csv"), "states": read("validation.csv")})
        analysis = json.dumps({"workflows": ["IAST_L", "DSL_common_EES", "EL_free"], "temperature": 300,
                               "pressures": [0.1, 1.0, 3.0], "y1": [0.2, 0.5, 0.8], "screening": {"floor": 10}})
        scored = json.dumps({"workflows": ["IAST_L", "EL_free"]})

        def sliced(method, payload, progress=None):
            web.start(method, payload, progress)
            slices = 0
            while True:
                out = json.loads(web.step(0.0))
                slices += 1
                if out["done"]:
                    return out["result"], slices

        web.call("open", opened)
        whole = [json.loads(web.call("analyze", analysis)), json.loads(web.call("benchmark", scored))]
        self.assertEqual(whole[0]["reports"][0]["workflows"], ["IAST_L", "DSL_common_EES", "EL_free"])
        self.assertEqual(len(whole[1]["ranking"]), 2)
        seen = []
        self.assertEqual(sliced("open", opened)[1], 1)
        first, slices = sliced("analyze", analysis, lambda done, total, label: seen.append(label))
        self.assertGreater(slices, 50)
        self.assertEqual(seen[:3], ["IAST_L", "DSL_common_EES", "EL_free"])
        self.assertEqual([first, sliced("benchmark", scored)[0]], whole)
        self.assertEqual(sliced("report", json.dumps({"floor": 10}))[0], json.loads(web.call("report", json.dumps({"floor": 10}))))
        self.assertIn("error", sliced("nothing", "{}")[0])
        self.assertIn("error", sliced("analyze", json.dumps({"workflows": ["IAST_L"], "temperature": 300, "pressures": [1.0], "y1": [0.5]}))[0])
        with self.assertRaises(RuntimeError):
            web.step()


class BundledExample(unittest.TestCase):
    def test_one_workflow_of_each_form_runs_through_the_bridge(self):
        # The page opens the bundled example and calls the bridge, as here, with one binary state.
        files = {entry["id"]: entry for entry in examples()}["synthetic"]["files"]
        state = "material,state_id,T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg\nsynthetic,one,300,1,0.15,0.33,0.37\n"
        opened = json.loads(web.call("open", json.dumps({"pure_1": files["pure_1"], "pure_2": files["pure_2"],
                                                         "calibration": files["calibration"], "states": state})))
        catalog = {row["workflow"]: row for row in opened["catalog"]}
        runnable = {key for key, row in catalog.items() if not row["missing"]}
        self.assertLessEqual(set(SMOKE), runnable)
        self.assertEqual({catalog[key]["family"] for key in SMOKE}, {catalog[key]["family"] for key in runnable})
        self.assertIn("RAST_DSL_Margules1_const", SMOKE)          # a workflow with a binary calibration
        result = json.loads(web.call("benchmark", json.dumps({"workflows": SMOKE})))
        self.assertEqual([row["workflow"] for row in result["rows"]], SMOKE)
        for row in result["rows"]:
            with self.subTest(workflow=row["workflow"]):
                self.assertIn(row["status"], ("ok", "extrapolated"), row.get("detail"))
                self.assertGreater(row["q1_pred_mol_kg"], 0)
                self.assertGreater(row["q2_pred_mol_kg"], 0)


if __name__ == "__main__":
    unittest.main()
