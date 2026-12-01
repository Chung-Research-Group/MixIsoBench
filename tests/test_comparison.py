"""Fair common-state scores on synthetic binary observations."""
import unittest

from mixture_isotherms.core.comparison import common_summary


def observation(number, outcomes, refs=(1., 1., 2.)):
    # Deliberately reuse state labels. Input row order distinguishes replicates.
    rows = []
    for wf, status, q1, q2 in outcomes:
        r = dict(state_id="duplicate", P_bar_abs=float(number), T_K=300, y1=.5,
                 workflow=wf, status=status)
        for key, ref in zip(("q1", "q2", "q_total"), refs):
            if ref is not None:
                r[f"{key}_ref_mol_kg"] = ref
        if q1 is not None:
            r.update(q1_pred_mol_kg=q1, q2_pred_mol_kg=q2, q_total_pred_mol_kg=q1+q2)
        rows.append(r)
    return rows


def get(rows, wf, key):
    return next(r for r in rows if (r["workflow"], r["quantity"]) == (wf, key))


class CommonComparisonTests(unittest.TestCase):
    def test_wrong_raw_order_reverses_on_common_points_excludes_blocked_route(self):
        rows = observation(1, [("A", "ok", 1.01, 1.01), ("B", "ok", 1.005, 1.005),
                               ("C", "missing_binary_calibration", None, None)])
        rows += observation(2, [("A", "extrapolated", 1., 1.), ("B", "ok", 2., 2.),
                                ("C", "missing_binary_calibration", None, None)])
        _, results = common_summary(lambda: iter(rows), ["A", "B", "C"])
        a = get(results, "A", "component_mean")
        b = get(results, "B", "component_mean")
        c = get(results, "C", "component_mean")
        self.assertEqual((a["n_requested_workflows"], a["n_compared_workflows"]), (3, 2))
        self.assertEqual((a["compared_workflows"], a["excluded_workflows"]), ("A;B", "C"))
        self.assertEqual((a["n_mae"], b["n_mae"], c["n_mae"]), (1, 1, 0))
        self.assertEqual((a["mae_rank"], b["mae_rank"], c["mae_rank"]), (2, 1, ""))
        self.assertAlmostEqual(a["mae_mol_kg"], .01)
        self.assertAlmostEqual(b["mae_mol_kg"], .005)
        self.assertEqual(b["n_workflow_supported"], 2)
        self.assertEqual(a["n_workflow_extrapolated"], 1)
        self.assertIn("missing_binary_calibration=2", c["excluded_reason"])

    def test_total_cancels_but_component_rank_does_not(self):
        rows = observation(1, [("A", "ok", 1.3, .7), ("B", "ok", 1.04, 1.04)])
        _, r = common_summary(rows, ["A", "B"])
        self.assertAlmostEqual(get(r, "A", "q_total")["mae_mol_kg"], 0.)
        self.assertAlmostEqual(get(r, "B", "q_total")["mae_mol_kg"], .08)
        self.assertAlmostEqual(get(r, "A", "component_mean")["mae_mol_kg"], .3)
        self.assertEqual(get(r, "B", "component_mean")["mae_rank"], 1)
        self.assertEqual(get(r, "A", "q_total")["mae_rank"], "")

    def test_zero_and_partial_observations_are_counted_per_quantity(self):
        models = [("A", "ok", 1., 2.), ("B", "ok", 1., 2.)]
        rows = (observation(1, models, refs=(0., 2., 2.)) +
                observation(2, models, refs=(None, 2., None)) +
                observation(3, models, refs=(None, None, 3.)))
        _, reports = common_summary(rows, ["A", "B"])
        q = get(reports, "A", "component_mean")
        self.assertEqual((q["n_mae"], q["n_mape"], q["mae_rank"], q["mape_rank"]), (1, 0, 1, ""))
        self.assertEqual(get(reports, "B", "component_mean")["mae_rank"], 1)
        self.assertEqual(get(reports, "A", "q2")["n_mape"], 2)
        self.assertEqual(get(reports, "A", "q_total")["n_mae"], 2)

    def test_disjoint_support_and_missing_component_do_not_create_ranks(self):
        miss = ("outside_pure_range", None, None)
        rows = observation(1, [("A", "ok", .1, .2), ("B", *miss)])
        rows += observation(2, [("A", *miss), ("B", "ok", .1, .2)])
        _, r = common_summary(rows, ["A", "B"])
        a = get(r, "A", "component_mean")
        self.assertEqual((a["n_common_supported"], a["n_compared_workflows"], a["mae_rank"]), (0, 2, ""))
        self.assertEqual(a["n_workflow_outside_without_prediction"], 1)
        rows = observation(1, [("A", "ok", .1, .2), ("B", "ok", .1, .2)],
                           refs=(None, None, .3))
        _, r = common_summary(rows, ["A", "B"])
        self.assertEqual(get(r, "A", "component_mean")["mae_rank"], "")
        self.assertAlmostEqual(get(r, "A", "q_total")["mae_mol_kg"], 0.)

    def test_incomplete_block_and_misordered_state_rejected(self):
        rows = observation(1, [("A", "ok", 1., 1.), ("B", "ok", 1., 1.)])
        with self.assertRaisesRegex(ValueError, "one row per workflow"):
            common_summary(rows[:-1], ["A", "B"])
        rows[1]["state_id"] = "different"
        with self.assertRaisesRegex(ValueError, "Inconsistent state_id"):
            common_summary(rows, ["A", "B"])


if __name__ == "__main__":
    unittest.main()
