"""Milestone 6 gate for the Python module (build it first with maturin)."""

import concurrent.futures
import multiprocessing
import os
import signal
import threading
import time
import unittest

import primerdesign

OLIGO = "AGCGGATAACAATTTCACAC"
CHEMISTRIES = [
    {"mg_mm": 0.5 + 0.5 * i, "k_mm": 20.0 + 15.0 * i, "dmso_pct": float(i)}
    for i in range(8)
]


def template(length, seed):
    out = []
    for _ in range(length):
        seed = (seed * 6364136223846793005 + 1) % 2**64
        out.append("ACGT"[seed >> 62])
    return "".join(out)


class Gate(unittest.TestCase):
    def test_eight_threads_with_different_chemistries(self):
        sequences = [template(20 + i % 8, i + 1) for i in range(200)]
        sessions = [primerdesign.ThermoSession(**c) for c in CHEMISTRIES]

        def work(i):
            session = sessions[i]
            tms = [session.calc_tm(s) for s in sequences]
            fresh = [primerdesign.calc_tm(s, **CHEMISTRIES[i]) for s in sequences]
            pairs = session.design(template(600, 5))
            return tms, fresh, pairs

        serial = [work(i) for i in range(8)]
        for tms, fresh, pairs in serial:
            self.assertEqual(tms, fresh)
            self.assertTrue(pairs["pairs"] and pairs["selection_optimal"])
        self.assertEqual(len({r[0][0] for r in serial}), 8)
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
            for _ in range(5):
                self.assertEqual(list(pool.map(work, range(8))), serial)

    def test_calc_tm_takes_under_two_microseconds(self):
        session = primerdesign.ThermoSession()
        best = float("inf")
        for _ in range(20):
            start = time.perf_counter()
            for _ in range(10_000):
                session.calc_tm(OLIGO)
            best = min(best, (time.perf_counter() - start) / 10_000)
        print(f"\ncalc_tm: {best * 1e6:.2f} µs")
        self.assertLess(best, 2e-6)

    @unittest.skipUnless(hasattr(os, "fork"), "needs fork")
    def test_forked_child_can_design_after_the_parent(self):
        session = primerdesign.ThermoSession()
        session.design(template(600, 5))
        child = multiprocessing.get_context("fork").Process(
            target=session.design, args=(template(600, 5),))
        child.start()
        child.join(30)
        hung = child.is_alive()
        if hung:
            child.kill()
        self.assertFalse(hung)
        self.assertEqual(child.exitcode, 0)

    @unittest.skipUnless(os.name == "posix", "needs SIGINT")
    def test_ctrl_c_stops_a_long_design(self):
        session = primerdesign.ThermoSession()
        long = template(200_000, 9)
        timer = threading.Timer(0.5, os.kill, (os.getpid(), signal.SIGINT))
        start = time.perf_counter()
        timer.start()
        with self.assertRaises(KeyboardInterrupt):
            # One design may end before the signal: keep designing until it.
            while time.perf_counter() - start < 5.0:
                session.design(long)
        self.assertLess(time.perf_counter() - start, 5.0)

    def test_reaction_temperature_changes_structures(self):
        oligo = "GGGCGCTTTTGCGCCC"
        other = primerdesign.ThermoSession(mg_mm=9.0, dmso_pct=10.0)
        self.assertEqual(other.calc_hairpin(oligo), primerdesign.ThermoSession().calc_hairpin(oligo))
        self.assertNotEqual(other.calc_hairpin(oligo, reaction_temp=60.0), other.calc_hairpin(oligo))

    def test_design_takes_the_primer_limits(self):
        session = primerdesign.ThermoSession()
        pairs = session.design(template(600, 5), gc_clamp=2, max_poly_x=3)["pairs"]
        self.assertTrue(pairs)
        for pair in pairs:
            for primer in (pair["left"], pair["right"]):
                self.assertTrue(set(primer[-2:]) <= set("GC"), primer)
        with self.assertRaises(ValueError):
            session.design(template(600, 5), opt_gc=90.0)

    def test_other_calls_and_errors(self):
        session = primerdesign.ThermoSession()
        self.assertLess(session.calc_hairpin("GGGCGCTTTTGCGCCC"), -1.0)
        self.assertIsNone(session.calc_dimer("AAAA", "AAAA"))
        self.assertLess(session.calc_dimer("ACGTACGTACGT"), -5.0)
        for bad in ["", "A", "ACGZ", "ACGTN"]:
            with self.assertRaises(ValueError):
                session.calc_tm(bad)
        with self.assertRaises(ValueError):
            primerdesign.ThermoSession(k_mm=0.0, mg_mm=0.0)
        with self.assertRaises(ValueError):
            primerdesign.calc_tm(OLIGO, k_mm=float("nan"))


if __name__ == "__main__":
    unittest.main()
