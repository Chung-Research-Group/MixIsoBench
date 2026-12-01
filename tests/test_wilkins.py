import unittest

from mixture_isotherms.multilayer.wilkins import select_dsbet


def component(name, kind, stage="unassessed", single=None):
    return dict(name=name, isotherm_type=kind, fit_stage=stage, single_model=single)


F200 = [component("CO2", "I", "dual_ok"), component("H2O", "II", "single_ok", "BET")]


class WilkinsGuideTests(unittest.TestCase):
    def test_pure_fit_branches(self):
        companion = component("B", "I", "single_ok")
        for kind, first, second in (("I", "SSL", "DSL"), ("II", "BET", "DSBET"), ("III", "GAB", "DSBET")):
            with self.subTest(kind=kind):
                initial = select_dsbet([component("A", kind), companion])
                self.assertIn(first, initial["components"][0]["next_action"])
                retry = select_dsbet([component("A", kind, "single_failed"), companion])
                self.assertIn(second, retry["components"][0]["next_action"])
                refused = select_dsbet([component("A", kind, "dual_failed"), companion])
                self.assertEqual(refused["stage"], "outside_dsbet")
                accepted = select_dsbet([component("A", kind, "single_ok", first), companion])
                self.assertEqual(accepted["stage"], "no_pairing")
                self.assertEqual(accepted["components"][0]["selected_model"], first)
                self.assertEqual(accepted["eligible_pairings"], [])
        self.assertEqual(select_dsbet([component("A", "unknown"), companion])["stage"], "pure_fit")
        self.assertEqual(select_dsbet([component("A", "III", "single_ok"), companion])["stage"], "pure_fit")

    def test_pairing_heuristic_and_evidence(self):
        dual = [component("A", "I", "dual_ok"), component("B", "III", "dual_ok")]
        for components, options, nonideal_first in ((dual, ["PP", "PN"], "PN"),
                                                    (F200, ["PP", "PN", "EES"], "EES")):
            for ordering in (components, components[::-1]):
                with self.subTest(options=options, names=[p["name"] for p in ordering]):
                    unknown = select_dsbet(ordering)
                    self.assertEqual(unknown["eligible_pairings"], options)
                    self.assertIsNone(unknown["first_pairing"])
                    self.assertFalse(unknown["used_binary_data"])
                    prior = select_dsbet(ordering, coadsorption="near_ideal", evidence="expected")
                    self.assertEqual(prior["first_pairing"], "PP")
                    self.assertFalse(prior["used_binary_data"])
                    observed = select_dsbet(ordering, coadsorption="nonideal", evidence="observed")
                    self.assertEqual(observed["first_pairing"], nonideal_first)
                    self.assertTrue(observed["used_binary_data"])

    def test_f200_is_single_site_bet_for_water(self):
        r = select_dsbet(F200, coadsorption="nonideal", evidence="expected")
        self.assertEqual([p["selected_model"] for p in r["components"]], ["DSL", "BET"])
        self.assertEqual(r["first_pairing"], "EES")
        self.assertIn("Wilkins_selected", r["scope"])
        self.assertIn("upper-layer affinity", r["scope"])

    def test_binary_observations_used_only_if_they_inform_a_pairing(self):
        for stage in ("unassessed", "single_ok", "dual_failed"):
            with self.subTest(stage=stage):
                components = [component("A", "I", stage), component("B", "I", "single_ok")]
                result = select_dsbet(components, coadsorption="nonideal", evidence="observed")
                self.assertEqual(result["evidence"], "observed")
                self.assertFalse(result["used_binary_data"])
        unspecified = select_dsbet(F200, evidence="observed")
        self.assertEqual(unspecified["evidence"], "observed")
        self.assertFalse(unspecified["used_binary_data"])
        rejected = select_dsbet(F200, evidence="observed", rejected_pairings=["PP"])
        self.assertTrue(rejected["used_binary_data"])

    def test_iterative_part_of_fig_s4(self):
        args = dict(coadsorption="near_ideal", evidence="observed")
        result = select_dsbet(F200, **args, rejected_pairings=["PP"])
        self.assertEqual(result["remaining_pairings"], ["PN", "EES"])
        self.assertIsNone(result["first_pairing"])
        accepted = select_dsbet(F200, **args, rejected_pairings=["PP"], accepted_pairing="PN")
        self.assertEqual(accepted["stage"], "accepted")
        self.assertEqual(accepted["accepted_pairing"], "PN")
        exhausted = select_dsbet(F200, **args, rejected_pairings=["PP", "PN", "EES"])
        self.assertEqual(exhausted["stage"], "exhausted")

    def test_inconsistent_records(self):
        dual = [component("A", "I", "dual_ok"), component("B", "II", "dual_ok")]
        for inputs, kwargs in (
            (F200, dict(coadsorption="near_ideal")),
            (F200, dict(rejected_pairings=["PP"])),
            (F200, dict(evidence="observed", rejected_pairings=["PP"], accepted_pairing="PP")),
            (dual, dict(evidence="expected", rejected_pairings=["EES"])),
            (F200, dict(evidence="expected", rejected_pairings=["PP", "PP"])),
            ([component("A", "II", "single_ok", "SSL"), dual[1]], {}),
            ([component("A", "unknown", "dual_ok"), dual[1]], {}),
            ([dual[0], dual[0]], {}),
            (dual[:1], {}),
        ):
            with self.subTest(inputs=inputs, kwargs=kwargs), self.assertRaises(ValueError):
                select_dsbet(inputs, **kwargs)
