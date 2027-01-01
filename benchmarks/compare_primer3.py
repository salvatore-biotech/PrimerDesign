"""Side-by-side measurements of PrimerDesign and primer3-py on one machine.

primer3-py (GPL-2.0-or-later) is used only as a black box; this script is not
part of any crate or wheel. It needs primer3-py >= 2.4.0 and the
`primerdesign` module in the same environment:

    python benchmarks/compare_primer3.py            # Markdown on stdout

Three things are measured: Tm against the measured values of Owczarzy et al.
(2008), speed of single calculations, and whole design runs.
"""

import json
import os
import platform
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import primer3
import primerdesign

DATA = Path(__file__).resolve().parent.parent / "crates/primerdesign-thermo/tests/data/owczarzy2008.tsv"
STRAND_NM = 2000.0  # total strand concentration of the article (Ct = 2 uM)
CHEM = {"k_mm": 50.0, "mg_mm": 1.5, "dntp_mm": 0.8, "dna_nm": 250.0}
P3_CHEM = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.8, "dna_conc": 250.0}
SIZES = (1_000, 10_000, 100_000)
TEMPLATES = 5


def accuracy():
    """|predicted - measured| Tm on every point of Tables 1 and 4."""
    points = [line.split("\t") for line in DATA.read_text().splitlines() if not line.startswith("#")]
    points = [(int(t), s, float(mon), float(mg), float(tm)) for t, s, mon, mg, tm in points]
    tools = {"PrimerDesign": lambda s, mon, mg: primerdesign.calc_tm(
        s, k_mm=mon, mg_mm=mg, dntp_mm=0.0, dna_nm=STRAND_NM)}
    for method in ("santalucia", "owczarzy"):
        tools[f"primer3-py, salt_corrections_method={method}"] = lambda s, mon, mg, m=method: primer3.calc_tm(
            s, mv_conc=mon, dv_conc=mg, dntp_conc=0.0, dna_conc=STRAND_NM, salt_corrections_method=m)
    groups = {
        "with Mg2+": lambda mg: mg > 0,
        "monovalent only": lambda mg: mg == 0,
    }
    print("## Tm against measured values (Owczarzy et al. 2008)\n")
    print("| Tool | Buffers | Points | Mean error °C | Median | 95th percentile | Bias |")
    print("|---|---|---:|---:|---:|---:|---:|")
    for name, tm in tools.items():
        for group, keep in groups.items():
            signed = [tm(s, mon, mg) - measured for _, s, mon, mg, measured in points if keep(mg)]
            absolute = sorted(map(abs, signed))
            print(f"| {name} | {group} | {len(signed)} | {statistics.mean(absolute):.2f} "
                  f"| {statistics.median(absolute):.2f} | {absolute[int(0.95 * len(absolute))]:.2f} "
                  f"| {statistics.mean(signed):+.2f} |")


def per_call(function, items, rounds=5):
    """Best of `rounds` mean times in microseconds."""
    best = float("inf")
    for _ in range(rounds):
        start = time.perf_counter()
        for item in items:
            function(item)
        best = min(best, (time.perf_counter() - start) / len(items))
    return best * 1e6


def dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def single_calls():
    """Reused objects and the same chemistry and temperature for both tools."""
    rng = random.Random(1)
    session = primerdesign.ThermoSession(**CHEM)
    p3 = primer3.thermoanalysis.ThermoAnalysis()
    p3.set_thermo_args(**P3_CHEM, temp_c=37.0)
    print("\n## Single calculations (\u00b5s per call, one thread, called from Python)\n")
    print("| Calculation | PrimerDesign | primer3-py |")
    print("|---|---:|---:|")
    twenty = [dna(rng, 20) for _ in range(5000)]
    print(f"| Tm, 20 nt, reused object | {per_call(session.calc_tm, twenty):.2f} "
          f"| {per_call(p3.calc_tm, twenty):.2f} |")
    print(f"| Tm, 20 nt, one-off function | {per_call(lambda s: primerdesign.calc_tm(s, **CHEM), twenty):.2f} "
          f"| {per_call(lambda s: primer3.calc_tm(s, **P3_CHEM), twenty):.2f} |")
    for length in (20, 25, 36):
        oligos = [dna(rng, length) for _ in range(500)]
        hairpin = per_call(lambda s: session.calc_hairpin(s, reaction_temp=37.0), oligos)
        dimer = per_call(lambda s: session.calc_dimer(s, reaction_temp=37.0), oligos)
        print(f"| Hairpin, {length} nt | {hairpin:.1f} | {per_call(p3.calc_hairpin, oligos):.1f} |")
        print(f"| Self-dimer, {length} nt | {dimer:.1f} | {per_call(p3.calc_homodimer, oligos):.1f} |")


P3_DESIGN = {
    "PRIMER_MIN_SIZE": 18, "PRIMER_OPT_SIZE": 20, "PRIMER_MAX_SIZE": 25,
    "PRIMER_MIN_TM": 57.0, "PRIMER_OPT_TM": 60.0, "PRIMER_MAX_TM": 63.0,
    "PRIMER_MIN_GC": 20.0, "PRIMER_MAX_GC": 80.0, "PRIMER_MAX_POLY_X": 4,
    "PRIMER_GC_CLAMP": 1, "PRIMER_OPT_GC_PERCENT": 50.0,
    "PRIMER_PAIR_MAX_DIFF_TM": 3.0,
    "PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE": 3, "PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE": 3, "PRIMER_MAX_NS_ACCEPTED": 0,
    "PRIMER_PRODUCT_SIZE_RANGE": [[100, 300]], "PRIMER_NUM_RETURN": 5,
    "PRIMER_SALT_MONOVALENT": 50.0, "PRIMER_SALT_DIVALENT": 1.5,
    "PRIMER_DNTP_CONC": 0.8, "PRIMER_DNA_CONC": 250.0,
}


def design_worker(tool, length, probe):
    """One process per tool, size and thread count, so peak memory is its own."""
    import resource

    session = primerdesign.ThermoSession(**CHEM)
    settings = dict(P3_DESIGN)
    if probe:
        # The probe limits of PrimerDesign's defaults.
        settings.update({
            "PRIMER_PICK_INTERNAL_OLIGO": 1,
            "PRIMER_INTERNAL_MIN_SIZE": 18, "PRIMER_INTERNAL_OPT_SIZE": 24,
            "PRIMER_INTERNAL_MAX_SIZE": 30, "PRIMER_INTERNAL_MIN_TM": 65.0,
            "PRIMER_INTERNAL_OPT_TM": 69.0, "PRIMER_INTERNAL_MAX_TM": 73.0,
            "PRIMER_INTERNAL_MIN_GC": 30.0, "PRIMER_INTERNAL_MAX_GC": 80.0,
            "PRIMER_INTERNAL_MAX_POLY_X": 4, "PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME": "hnnnn",
            "PRIMER_INTERNAL_SALT_MONOVALENT": 50.0, "PRIMER_INTERNAL_SALT_DIVALENT": 1.5,
            "PRIMER_INTERNAL_DNTP_CONC": 0.8, "PRIMER_INTERNAL_DNA_CONC": 250.0,
        })
    times, pairs = [], []
    for seed in range(TEMPLATES):
        template = dna(random.Random(100 + seed), length)
        start = time.perf_counter()
        if tool == "primerdesign":
            found = len(session.design(template, product_size=(100, 300), num_return=5, probe=probe)["pairs"])
        else:
            arguments = {"SEQUENCE_TEMPLATE": template}
            result = primer3.design_primers(arguments, settings)
            found = result["PRIMER_PAIR_NUM_RETURNED"]
        times.append(time.perf_counter() - start)
        pairs.append(found)
    print(json.dumps({"ms": statistics.median(times) * 1e3, "pairs": sum(pairs),
                      "peak_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}))


def designs(probe=False):
    cores = os.cpu_count()
    runs = (("PrimerDesign, 1 thread", "primerdesign", 1),
            (f"PrimerDesign, {cores} threads", "primerdesign", cores),
            ("primer3-py (single-threaded)", "primer3", 1))
    title = "Design with a qPCR probe" if probe else "Whole design"
    print(f"\n## {title} (product 100-300 bp, 5 pairs, median of "
          f"{TEMPLATES} random templates)\n")
    print("| Template | Tool | Time ms | Pairs returned | Peak memory MB |")
    print("|---|---|---:|---:|---:|")
    for length in SIZES:
        for name, tool, threads in runs:
            done = subprocess.run(
                [sys.executable, __file__, "--worker", tool, str(length), str(int(probe))], check=True,
                capture_output=True, text=True, env={**os.environ, "RAYON_NUM_THREADS": str(threads)})
            out = json.loads(done.stdout)
            print(f"| {length // 1000} kb | {name} | {out['ms']:.0f} | {out['pairs']}/{5 * TEMPLATES} "
                  f"| {out['peak_mb']:.0f} |", flush=True)


def large_worker():
    """Times in ms and pairs returned, for larger requests."""
    session = primerdesign.ThermoSession(**CHEM)
    for length in SIZES:
        for count in (20, 50, 100):
            ours, theirs, found_ours, found_theirs = [], [], 0, 0
            for seed in range(TEMPLATES):
                template = dna(random.Random(100 + seed), length)
                start = time.perf_counter()
                result = session.design(template, product_size=(100, 300), num_return=count)
                ours.append(time.perf_counter() - start)
                found_ours += len(result["pairs"])
                start = time.perf_counter()
                result = primer3.design_primers(
                    {"SEQUENCE_TEMPLATE": template}, dict(P3_DESIGN, PRIMER_NUM_RETURN=count))
                theirs.append(time.perf_counter() - start)
                found_theirs += result["PRIMER_PAIR_NUM_RETURNED"]
            print(f"| {length // 1000} kb | {count} | {statistics.median(ours) * 1e3:.0f} "
                  f"| {statistics.median(theirs) * 1e3:.0f} | {found_ours} / {found_theirs} |",
                  flush=True)


def large_requests():
    print(f"\n## Larger requests (one thread, median of {TEMPLATES} random templates)\n")
    print("| Template | Pairs asked | PrimerDesign ms | primer3-py ms "
          "| Pairs returned (PrimerDesign / primer3-py) |")
    print("|---:|---:|---:|---:|---:|", flush=True)
    subprocess.run([sys.executable, __file__, "--large"], check=True,
                   env={**os.environ, "RAYON_NUM_THREADS": "1"})


def libraries():
    """Mispriming-library screening on random libraries of 1 kb sequences.

    primer3-py is timed inside a running Python, PrimerDesign as a whole
    command (start and file reading included), so the comparison leans
    towards primer3-py.
    """
    root = Path(__file__).resolve().parent.parent
    cli = os.environ.get("PRIMERDESIGN_CLI", str(root / "target/release/primerdesign"))
    if not Path(cli).is_file():
        print(f"\n## Design with a mispriming library\n\nSkipped: no program at {cli}.")
        return
    print("\n## Design with a mispriming library (one thread, maximum score 12, median of "
          f"{TEMPLATES} random templates)\n")
    print("| Library | Template | PrimerDesign ms | primer3-py ms | Pairs (PrimerDesign / primer3-py) |")
    print("|---:|---:|---:|---:|---:|")
    settings = dict(P3_DESIGN, PRIMER_MAX_LIBRARY_MISPRIMING=12.0)
    rng = random.Random(9)
    with tempfile.TemporaryDirectory() as folder:
        for count in (10, 100):
            library = {f"r{i}": dna(rng, 1000) for i in range(count)}
            library_path = Path(folder, "library.fa")
            library_path.write_text("".join(f">{k}\n{v}\n" for k, v in library.items()))
            for length in (1_000, 10_000):
                ours, theirs, found_ours, found_theirs = [], [], 0, 0
                for seed in range(TEMPLATES):
                    template = dna(random.Random(100 + seed), length)
                    template_path = Path(folder, "template.fa")
                    template_path.write_text(f">t\n{template}\n")
                    command = [cli, "design", str(template_path), "--threads", "1",
                               "--mispriming-library", str(library_path),
                               "--product-size", "100-300", "--output", "tsv"]
                    start = time.perf_counter()
                    done = subprocess.run(command, check=True, capture_output=True, text=True)
                    ours.append(time.perf_counter() - start)
                    found_ours += len(done.stdout.strip().splitlines()) - 1
                    start = time.perf_counter()
                    result = primer3.design_primers(
                        {"SEQUENCE_TEMPLATE": template}, settings, misprime_lib=library)
                    theirs.append(time.perf_counter() - start)
                    found_theirs += result["PRIMER_PAIR_NUM_RETURNED"]
                print(f"| {count} kb | {length // 1000} kb | {statistics.median(ours) * 1e3:.0f} "
                      f"| {statistics.median(theirs) * 1e3:.0f} | {found_ours} / {found_theirs} |",
                      flush=True)


def main():
    version = tuple(int(x) for x in primer3.__version__.split(".")[:2])
    if version < (2, 4):
        raise SystemExit(f"primer3-py >= 2.4.0 is required, found {primer3.__version__}")
    if sys.argv[1:2] == ["--worker"]:
        design_worker(sys.argv[2], int(sys.argv[3]), sys.argv[4] == "1")
        return
    if sys.argv[1:2] == ["--large"]:
        large_worker()
        return
    print(f"primer3-py {primer3.__version__}, Python {platform.python_version()}, "
          f"{platform.machine()}, {os.cpu_count()} cores\n")
    if sys.argv[1:2] == ["--singles"]:
        single_calls()
        return
    accuracy()
    single_calls()
    designs()
    designs(probe=True)
    large_requests()
    libraries()


if __name__ == "__main__":
    main()
