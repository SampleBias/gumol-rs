import unittest

from phase6_statistics import comparison, expected_cells, family_decision, panel, summarize


def synthetic_screen():
    replicas = []
    for family, name, temp, replicate in expected_cells():
        mean = 2 + .01 * replicate
        if temp == "330.00":
            mean += {"C195S": -.5, "R213G": -.48, "R334X": -.5, "E343K": .1}.get(name, .2)
        frames = [[i*5000, i*10., 0. if i == 1 else mean*2000/1999] for i in range(1,2001)]
        replicas.append(dict(protein=family, construct=name, temperature_K=temp, replicate=replicate,
                             state="complete", gates=dict(model=True, sampling=True, chemistry=True,safety=True), frames=frames))
    return {"kind":"phase6-synthetic-screen-v1", "replicas":replicas}


class StatisticsTests(unittest.TestCase):
    def test_welch_and_pcg64_reference(self):
        arms = [[{"status":"usable", "mean_angstrom":base + i/10} for i in range(5)]
                for base in (1.,1.5,2.,1.8)]
        c = comparison(arms, 1628409888)
        self.assertAlmostEqual(c["effect_angstrom"], -.7)
        self.assertAlmostEqual(c["degrees_of_freedom"], 16.)
        self.assertAlmostEqual(c["standard_error_angstrom"], .02**.5)
        self.assertAlmostEqual(c["half_width_angstrom"], 2.119905299 * .02**.5)
        # The two-sided t tail at 16 df is the integral of (1-u²)^7 after substitution.
        from math import comb, sqrt
        u = .7/sqrt(.7**2 + 16*.02)
        def integral(x):
            return sum((-1)**k * comb(7,k) * x**(2*k+1)/(2*k+1) for k in range(8))
        self.assertAlmostEqual(c["p_raw"], 1-integral(u)/integral(1), places=12)
        for value, expected in zip(c["bootstrap_95_angstrom"], [-.94,-.46]):
            self.assertAlmostEqual(value, expected)
        arms[0] = [{"status":"usable", "mean_angstrom":0.7}]*5
        self.assertEqual(comparison(arms, 1)["status"], "unassessable")

    def test_unequal_variances(self):
        arms = [[{"status": "usable", "mean_angstrom": 3. + i*scale} for i in range(5)]
                for scale in (1., 2., 3., 4.)]
        c = comparison(arms, 476094568)
        self.assertAlmostEqual(c["standard_error_angstrom"], 15.**.5)
        self.assertAlmostEqual(c["degrees_of_freedom"], 3600/354)
        self.assertAlmostEqual(c["p_raw"], 1.)

    def test_windows_and_sampling_gate(self):
        frames = [[i*5000, i*10., float(i-1)] for i in range(1,2001)]
        row = dict(state="complete", gates=dict(model=True,sampling=True,chemistry=True,safety=True), frames=frames)
        s = summarize(row)
        self.assertEqual(s["block_means_angstrom"], [199.5,599.5,999.5,1399.5,1799.5])
        self.assertEqual(s["mean_angstrom"], 999.5)
        self.assertEqual(s["terminal_mean_angstrom"], 1799.5)
        self.assertAlmostEqual(s["temporal_slope_angstrom_per_ps"], 0.1)
        self.assertEqual(s["within_replica_variance_angstrom2"], 2000 * 2001 / 12)
        row["gates"]["sampling"] = False
        self.assertEqual(summarize(row)["status"], "unassessable")
        frames[1][1] += .02
        self.assertEqual(summarize(row)["frame_index"], 2)
        frames.pop()
        self.assertEqual(summarize(row)["frame_count"], 1999)

    def test_holm_eligibility_and_tie_boundary(self):
        def case(p, effect):
            return dict(status="assessable", p_raw=p, half_width_angstrom=.5, effect_angstrom=effect,
                        pointwise_95_angstrom=[effect-.5,effect+.5])
        pair = {"a":case(.015,-.9),"b":case(.02,-.86)}
        self.assertEqual(family_decision(pair)["status"], "tied")
        self.assertEqual([c["p_holm"] for c in pair.values()], [.03,.03])
        pair["a"]["half_width_angstrom"] = .5001
        self.assertEqual(family_decision(pair)["demonstration_lead"], "b")
        pair["b"]["pointwise_95_angstrom"][1] = 0.
        self.assertEqual(family_decision(pair)["status"], "none_eligible")

    def test_panel_and_missingness(self):
        data = synthetic_screen()
        data["replicas"].reverse()
        result = panel(data)
        self.assertEqual(len(result["replicas"]), 80)
        self.assertEqual(result["families"]["SOD3"]["status"], "tied")
        self.assertEqual(result["families"]["CXCR4"]["demonstration_lead"], "R334X")
        for role in ("control", "comparator"):
            self.assertEqual(sum(r["role"] == role for r in result["replicas"]), 10)
        result = panel({"kind":data["kind"], "replicas":[dict(protein="SOD3", construct="C195S",
            replicate=1, temperature_K="330.00", state="failed", reason="interrupted")]})
        self.assertEqual(result["families"]["SOD3"]["status"], "incomplete_family")
        self.assertEqual(sum(r["status"]=="missing" for r in result["replicas"]), 79)
        self.assertEqual(sum(r.get("reason")=="interrupted" for r in result["replicas"]), 1)
        a = data["replicas"][0]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            panel({"kind":data["kind"], "replicas":[a,a]})
        with self.assertRaisesRegex(ValueError, "synthetic"):
            panel({"kind":"phase6-engineering-backbone-rmsd","replicas":[]})


if __name__ == "__main__":
    unittest.main()
