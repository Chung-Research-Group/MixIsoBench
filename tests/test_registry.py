import csv
import io
import subprocess
import sys
import unittest
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path

from mixture_isotherms.core import registry
from mixture_isotherms.cli import catalog, main

ROOT = Path(__file__).resolve().parents[1]


class Classification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = registry.numbered_workflows()

    def test_families(self):
        self.assertEqual(len(registry.FAMILIES), 8)
        counts = Counter(row["model_family"] for row in self.rows.values())
        self.assertEqual([counts[family] for family in registry.FAMILIES], [21, 14, 43, 3, 16, 7, 8, 2])

    def test_readme_index_has_the_order_of_the_families(self):
        text = (ROOT / "README.md").read_text(encoding="utf-8")
        index = text[text.index("<!-- model-index:start -->"):text.index("<!-- model-index:end -->")]
        listed = [line.split("](")[0].lstrip("| [") for line in index.splitlines() if line.startswith("| [")]
        self.assertEqual(listed, list(registry.FAMILIES))

    def test_families_are_in_order_of_the_first_model(self):
        first = {family: min(int(row["origin_year"]) for row in self.rows.values() if row["model_family"] == family)
                 for family in registry.FAMILIES}
        self.assertEqual([first[family] for family in registry.FAMILIES], [1931, 1946, 1965, 1965, 1973, 1981, 1986, 2022])
        self.assertEqual({key for key, row in self.rows.items() if row["model_family"] == "Thermodynamic Langmuir models"},
                         {"Chen_gL_predictive", "Chen_gL"})

    def test_each_workflow_has_one_value_for_each_attribute(self):
        for name, values in registry.ATTRIBUTES.items():
            self.assertEqual(values[0], "none")
            used = {row[name] for row in self.rows.values()}
            self.assertEqual(used, set(values), name)          # each value of the list is in use

    def test_attributes_cross_the_families(self):
        def families(name, value):
            return {row["model_family"] for row in self.rows.values() if row[name] == value}

        def ids(name, value):
            return {key for key, row in self.rows.items() if row[name] == value}

        # The local-composition activity coefficient models are in four families, not only in the family of gL.
        local = set().union(*(families("nonideality", value) for value in ("Wilson", "NRTL", "aNRTL", "mNRTL", "UNIQUAC")))
        self.assertEqual(local, {"Lattice and exchange models", "Multilayer forms", "Adsorbed solution theories",
                                 "Thermodynamic Langmuir models"})
        self.assertEqual(ids("nonideality", "aNRTL"), {"aNRTL_tL_predictive", "Chen_gL_predictive", "Chen_gL", "VSM_aNRTL",
                                                      "gBET_VLE", "RAST_DSL_SPD_aNRTL"})
        self.assertEqual(ids("nonideality", "Wilson"), {"VST_Wilson_original", "VST_Wilson_shared", "RAST_DSL", "RAST_T",
                                                       "RAST_T_generalized"})
        self.assertEqual(Counter(row["nonideality"] for row in self.rows.values())["none"], 77)
        # A surface with two sites, regions or an energy distribution is in six families.
        self.assertEqual(len(ids("heterogeneity", "two-site")), 18)
        self.assertEqual(ids("heterogeneity", "regions"), {"MREL", "MR_MSL", "MSAM_Jensen"})
        self.assertEqual(ids("heterogeneity", "energy distribution"),
                         {"AHEL_uniform", "HIAS_binomial", "HEL_matched_U", "Nitta_mobile", "HIAS_U_matched", "HIAS_U_SM",
                          "JR_Gaussian_rho", "Nakahara_HdB"})
        explicit = {row["model_family"] for row in self.rows.values() if row["heterogeneity"] != "none"}
        self.assertEqual(len(explicit), 6)
        # The size of the molecules: each size-corrected explicit form, and workflows in four more families.
        self.assertEqual(families("size_effect", "capacity correction"), {"Size-corrected explicit forms"})
        self.assertEqual(len(ids("size_effect", "capacity correction")), 7)
        self.assertEqual(ids("size_effect", "multisite"), {"multisite_Langmuir", "MR_MSL", "Nitta_heterogeneous",
                                                           "MSL_W_binary", "IAST_kmer_1D"})
        self.assertEqual(ids("size_effect", "area ratio"), {"Chen_gL_predictive", "Chen_gL", "gBET_VLE", "Masukawa"})
        self.assertEqual(ids("size_effect", "regions"), {"MREL"})
        self.assertEqual(ids("size_effect", "covolume"),
                         {"EOS2D_vdW", "EOS2D_ZGR", "EOS2D_Eyring", "EOS2D_SRK", "EOS2D_PR", "Franses_SPT", "Nitta_mobile",
                          "Nakahara_HdB"})

    def test_catalogue_output_and_control(self):
        control = catalog()["IAST_tabulated"]
        self.assertEqual([control[name] for name in registry.ATTRIBUTES], ["none"] * 3)
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["workflows"]), 0)
        rows = list(csv.DictReader(io.StringIO(out.getvalue())))
        self.assertTrue(set(registry.ATTRIBUTES) <= set(rows[0]))
        self.assertEqual(next(r for r in rows if r["workflow"] == "CAMT_GM")["nonideality"], "mean-field")

    def test_the_two_indexes_are_current(self):
        done = subprocess.run([sys.executable, str(ROOT / "tools" / "render_catalog.py"), "--check"],
                              capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertIn("**114 workflows for 64 models in eight families**", (ROOT / "README.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
