import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from mixture_isotherms.core import aif
from mixture_isotherms import web
from mixture_isotherms.cli import main
from mixture_isotherms.web import Session

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def pure_aif(gas, temperature, pressures_kpa, loadings, *, units="mmol/g", extra=""):
    """A pure-component isotherm AIF with the data names of version 1.0.0."""
    rows = "\n".join(f"        {n} {p!r} 101.325 {q!r}" for n, (p, q) in enumerate(zip(pressures_kpa, loadings), 1))
    return f"""# test file
data_{gas.replace(' ', '_')}_{temperature}

    _audit_aif_version                "1.0.0"
    _exptl_temperature                {temperature}
    _exptl_method                     "volumetric"
    _adsnt_material_name              'test solid'
    _adsorptive_name                  "{gas}"
    _units_temperature                "K"
    _units_pressure                   "kPa"
    _units_sorbed_amount              "{units}"
{extra}
    loop_
        _adsorp_index
        _adsorp_pressure
        _adsorp_p0
        _adsorp_amount
{rows}
"""


def table(text):
    return list(csv.DictReader(io.StringIO(text)))


class AifReader(unittest.TestCase):
    def test_pure_isotherm_units_and_names(self):
        text = pure_aif("Nitrogen", 298.15, [0.0, 10.0, 50.0, 100.0], [0.0, 0.1, 0.4, 0.7])
        self.assertTrue(aif.is_aif(text))
        self.assertFalse(aif.is_aif("T_K,f_bar,q_mol_kg\n300,1,1\n"))
        out, notes = aif.pure_table(text)
        rows = table(out)
        self.assertEqual(list(rows[0]), ["material", "component", "T_K", "f_bar", "q_mol_kg"])
        self.assertEqual([(r["f_bar"], r["q_mol_kg"]) for r in rows], [("0.1", "0.1"), ("0.5", "0.4"), ("1", "0.7")])
        self.assertEqual({(r["material"], r["component"], r["T_K"]) for r in rows}, {("test solid", "N2", "298.15")})
        self.assertIn("N2 at 298.15 K: pressure from kPa to bar", notes)
        self.assertIn("N2 at 298.15 K: 1 point with zero pressure or negative loading left out", notes)

    def test_loading_units(self):
        # 22.414 cm3 of gas at STP is 1 mmol. 44.009 mg of CO2 is 1 mmol.
        volume = table(aif.pure_table(pure_aif("CO2", 300, [100.0, 200.0], [22.414, 44.828], units="cm3(STP)/g"))[0])
        self.assertEqual([float(r["q_mol_kg"]) for r in volume], [1.0, 2.0])
        mass = table(aif.pure_table(pure_aif("Carbon dioxide", 300, [100.0, 200.0], [44.009, 88.018], units="mg/g"))[0])
        np.testing.assert_allclose([float(r["q_mol_kg"]) for r in mass], [1.0, 2.0], rtol=1e-12)
        self.assertEqual(mass[0]["component"], "CO2")
        self.assertAlmostEqual(aif.molar_mass("CO2"), 44.009)
        self.assertAlmostEqual(aif.molar_mass("C3H8"), 44.097)
        self.assertIsNone(aif.molar_mass("Unobtainium"))
        with self.assertRaisesRegex(ValueError, "wt%"):
            aif.pure_table(pure_aif("CO2", 300, [100.0, 200.0], [1.0, 2.0], units="wt%"))
        with self.assertRaisesRegex(ValueError, "molar mass"):
            aif.pure_table(pure_aif("Refrigerant X", 300, [100.0, 200.0], [1.0, 2.0], units="mg/g"))

    def test_other_layouts(self):
        # Names of earlier files, a temperature in degrees Celsius, quotes, a comment, a desorption loop.
        text = """data_old
_exptl_adsorptive 'CH4'   # the gas
_sample_material_id "old solid"
_exptl_temperature 25
_units_temperature C
_units_pressure bar
_units_loading mol/kg
_exptl_isotherm_type excess
loop_
_adsorp_pressure
_adsorp_amount
0.5 1.0
1.0 1.5
loop_
_desorp_pressure
_desorp_amount
0.5 1.2
"""
        out, notes = aif.pure_table(text)
        self.assertEqual([(r["component"], r["T_K"], r["f_bar"], r["q_mol_kg"]) for r in table(out)],
                         [("CH4", "298.15", "0.5", "1"), ("CH4", "298.15", "1", "1.5")])
        self.assertTrue(any("excess" in n for n in notes) and any("desorption" in n for n in notes))
        with self.assertRaisesRegex(ValueError, "line 5: 3 values for 2 columns"):
            aif.parse("data_x\nloop_\n_adsorp_pressure\n_adsorp_amount\n1 2 3\n4 5 6\n")
        with self.assertRaisesRegex(ValueError, "pressure unit"):
            aif.pure_table(text.replace("_units_pressure bar", "_units_pressure furlong"))
        with self.assertRaisesRegex(ValueError, "no adsorption loop"):
            aif.pure_table("data_x\n_exptl_temperature 300\n_adsorp_note none\n")

    def test_several_files_make_one_table(self):
        files = [pure_aif("CO2", t, [10.0, 100.0], [0.5 / n, 1.5 / n]) for n, t in enumerate((300, 320), 1)]
        rows = table(aif.pure_table(files + ["T_K,f_bar,q_mol_kg,component\n340,0.1,0.2,CO2\n340,1,0.6,CO2\n"])[0])
        self.assertEqual(sorted({r["T_K"] for r in rows}), ["300", "320", "340"])
        self.assertEqual(len(rows), 6)
        with self.assertRaisesRegex(ValueError, "more than one component"):
            aif.pure_table([files[0], pure_aif("N2", 320, [10.0, 100.0], [0.1, 0.2])])
        with self.assertRaisesRegex(ValueError, "missing columns"):
            aif.pure_table([files[0], "a,b\n1,2\n"])

    def test_binary_states(self):
        text = """data_mixture
_audit_aif_version "1.0.0"
_exptl_temperature 300
_adsnt_material_name "test solid"
loop_
_adsorptive_component_index
_adsorptive_component_name
1 "N2"
2 "Carbon dioxide"
_units_temperature K
_units_pressure Pa
_units_sorbed_amount mmol/g
_units_composition_type mole_fraction
loop_
_adsorp_index
_adsorp_pressure
_adsorp_composition_component_1
_adsorp_composition_component_2
_adsorp_amount_component_1
_adsorp_amount_component_2
1 100000 0.85 0.15 0.2 1.1
2 200000 0.50 0.50 0.1 2.0
"""
        rows = table(aif.states_table(text)[0])
        self.assertEqual([(r["component_1"], r["component_2"], r["P_bar_abs"], r["y1"], r["q1_ref_mol_kg"], r["q2_ref_mol_kg"])
                          for r in rows], [("N2", "CO2", "1", "0.85", "0.2", "1.1"), ("N2", "CO2", "2", "0.5", "0.1", "2")])
        swapped, notes = aif.states_table(text, ("CO2", "N2"))
        self.assertEqual([(r["component_1"], r["y1"], r["q1_ref_mol_kg"], r["q2_ref_mol_kg"]) for r in table(swapped)],
                         [("CO2", "0.15", "1.1", "0.2"), ("CO2", "0.5", "2", "0.1")])
        self.assertIn("components exchanged to the order of the pure-component tables", notes)
        with self.assertRaisesRegex(ValueError, "add to 1"):
            aif.states_table(text.replace("0.85 0.15", "0.85 0.10"))
        with self.assertRaisesRegex(ValueError, "more than two components"):
            aif.states_table(text.replace("_adsorp_amount_component_2\n", "_adsorp_amount_component_2\n_adsorp_amount_component_3\n")
                             .replace("0.2 1.1", "0.2 1.1 0").replace("0.1 2.0", "0.1 2.0 0"))
        with self.assertRaisesRegex(ValueError, "no mixture loop"):
            aif.states_table(pure_aif("CO2", 300, [10.0, 100.0], [0.5, 1.5]))


class AifInTheDriver(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The synthetic example, written as AIF files in kPa and cm3(STP)/g.
        cls.csv = {name: (EXAMPLE / f"{name}.csv").read_text() for name in ("pure_1", "pure_2", "validation")}
        cls.aif = {}
        for name in ("pure_1", "pure_2"):
            rows = table(cls.csv[name])
            cls.aif[name] = pure_aif(rows[0]["component"], 300, [100 * float(r["f_bar"]) for r in rows],
                                     [22.414 * float(r["q_mol_kg"]) for r in rows], units="cm3(STP)/g") \
                .replace("'test solid'", "'synthetic'")

    def test_aif_tables_give_the_results_of_the_csv_tables(self):
        direct = Session(self.csv["pure_1"], self.csv["pure_2"], states=self.csv["validation"])
        read = Session(self.aif["pure_1"], [self.aif["pure_2"]], states=self.csv["validation"])
        self.assertEqual(read.labels, direct.labels)
        self.assertEqual(sorted(read.converted), ["pure_1", "pure_2"])
        self.assertIn("CO2 at 300 K: loading from cm3(STP)/g to mol/kg", read.info()["notes"]["pure_1"])
        for a, b in zip(read.curves, direct.curves):
            np.testing.assert_allclose(a[300.0], b[300.0], rtol=1e-9)
        workflows = ["IAST_L", "DSL_free_aligned"]
        one, two = direct.benchmark(workflows), read.benchmark(workflows)
        for x, y in zip(one["ranking"], two["ranking"]):
            np.testing.assert_allclose(y["mape"]["q1"], x["mape"]["q1"], rtol=1e-6, atol=1e-5)
        self.assertGreater(one["ranking"][0]["mape"]["q1"], 0.1)          # IAST_L has a real error here

    def test_bridge_and_command_line(self):
        opened = json.loads(web.call("open", json.dumps({"pure_1": [self.aif["pure_1"]], "pure_2": self.aif["pure_2"]})))
        self.assertEqual(opened["info"]["temperatures"], [300.0])
        self.assertTrue(opened["converted"]["pure_1"].startswith("material,component,T_K,f_bar,q_mol_kg\nsynthetic,CO2,300,"))
        bad = json.loads(web.call("open", json.dumps({"pure_1": self.aif["pure_1"].replace("kPa", "furlong"),
                                                      "pure_2": self.aif["pure_2"]})))
        self.assertIn("pressure unit", bad["error"])
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            for name, text in self.aif.items():
                (folder / f"{name}.aif").write_text(text)
            (folder / "states.csv").write_text(self.csv["validation"])
            code = main(["predict", "--pure-1", str(folder / "pure_1.aif"), "--pure-2", str(folder / "pure_2.aif"),
                         "--states", str(folder / "states.csv"), "--workflow", "IAST_L", "--output", str(folder / "out.csv")])
            self.assertEqual(code, 0)
            rows = table((folder / "out.csv").read_text())
            self.assertEqual({r["status"] for r in rows}, {"ok"})
            self.assertEqual({(r["component_1"], r["component_2"]) for r in rows}, {("CO2", "CH4")})


if __name__ == "__main__":
    unittest.main()
