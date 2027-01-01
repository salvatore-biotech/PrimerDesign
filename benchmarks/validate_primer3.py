"""Black-box comparison with primer3-py (>= 2.4.0), used only as an oracle.

This script is not part of the distributed code. It needs primer3-py and the
`primerdesign` module installed in the same environment. Differences are
reported, not judged: the two programs make different model choices.
"""

import random
import statistics
import time

import primer3
import primerdesign

MONOVALENT, MAGNESIUM, DNTP, DNA = 50.0, 1.5, 0.8, 250.0


def main(count=2000, seed=1):
    version = tuple(int(x) for x in primer3.__version__.split(".")[:2])
    if version < (2, 4):
        raise SystemExit(f"primer3-py >= 2.4.0 is required, found {primer3.__version__}")
    rng = random.Random(seed)
    oligos = ["".join(rng.choice("ACGT") for _ in range(rng.randint(18, 30))) for _ in range(count)]
    session = primerdesign.ThermoSession(k_mm=MONOVALENT, mg_mm=MAGNESIUM, dntp_mm=DNTP, dna_nm=DNA)
    print(f"primer3-py {primer3.__version__}, {count} random oligos of 18-30 nt")
    for label, mg, dntp in (("monovalent only", 0.0, 0.0), ("with Mg2+ and dNTP", MAGNESIUM, DNTP)):
        current = primerdesign.ThermoSession(k_mm=MONOVALENT, mg_mm=mg, dntp_mm=dntp, dna_nm=DNA,
                                             monovalent_salt="owczarzy")
        deltas = [
            current.calc_tm(s)
            - primer3.calc_tm(s, mv_conc=MONOVALENT, dv_conc=mg, dntp_conc=dntp, dna_conc=DNA,
                              tm_method="santalucia", salt_corrections_method="owczarzy")
            for s in oligos
        ]
        absolute = sorted(abs(d) for d in deltas)
        print(f"Tm, {label}: mean {statistics.mean(deltas):+.3f} °C, median |d| "
              f"{statistics.median(absolute):.3f}, 99th percentile {absolute[int(0.99 * count)]:.3f}, "
              f"max {absolute[-1]:.3f}")
    for name, call in (("primerdesign", session.calc_tm), ("primer3-py", primer3.calc_tm)):
        start = time.perf_counter()
        for s in oligos * 10:
            call(s)
        print(f"calc_tm {name}: {(time.perf_counter() - start) / (10 * count) * 1e6:.2f} µs")


if __name__ == "__main__":
    main()
