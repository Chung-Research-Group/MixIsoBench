import copy
import json
import math
from pathlib import Path
import unittest

from mixture_isotherms.calculators.grant_manes import predict


class GrantManesTests(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1] / "examples/special/grant_manes/bpl_ethane_ethylene.json"
        self.state = json.loads(path.read_text())

    def test_bpl_example_and_exchange(self):
        uptake = predict(**self.state)
        for result, expected in zip(uptake, [5.225377576, 1.144452375]):
            self.assertAlmostEqual(result, expected)
        self.state["components"].reverse()
        for result, expected in zip(predict(**self.state), reversed(uptake)):
            self.assertAlmostEqual(result, expected)

    def test_exact_composition_volume_and_pure_limit(self):
        # For equal normal-boiling volumes x_i is proportional to f_i/f_i,sat.
        a, b = self.state["components"]
        for comp, f, v in [(a, 1, 60), (b, 2, 80)]:
            comp.update(normal_boiling_volume_cm3_mol=50, saturation_fugacity_bar=12,
                        gas_fugacity_bar=f, gas_partial_pressure_bar=f,
                        saturated_volume_table=[[1, v], [6, v]])
        u = 8.314462618 * self.state["temperature_K"] / 50 * math.log(4)
        self.state["characteristic_curve"] = [[0, 400], [2 * u, 200]]
        first, second = predict(**self.state)
        self.assertAlmostEqual(first + second, 300 / ((60 + 2 * 80) / 3))
        self.assertAlmostEqual(second / first, 2)
        a.update(gas_fugacity_bar=0, gas_partial_pressure_bar=0)
        first, second = predict(**self.state)
        target = 8.314462618 * self.state["temperature_K"] / 50 * math.log(6)
        self.assertEqual(first, 0)
        self.assertAlmostEqual(second, (400 - 100 * target / u) / 80)
        b.update(gas_fugacity_bar=0, gas_partial_pressure_bar=0)
        self.assertEqual(predict(**self.state), [0, 0])

    def test_range_guards(self):
        for replacement in [dict(critical_temperature_K=200), dict(saturated_volume_table=[[10, 60], [11, 65]]),
                            dict(gas_partial_pressure_bar=0), dict(gas_fugacity_bar=1000)]:
            state = copy.deepcopy(self.state)
            state["components"][0].update(replacement)
            with self.subTest(replacement=replacement), self.assertRaises(ValueError):
                predict(**state)
