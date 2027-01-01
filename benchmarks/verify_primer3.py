"""Let Primer3 judge the primers PrimerDesign picks, with the same limits.

Black-box use of primer3-py (>= 2.4.0); this script is not part of any crate or
wheel. Every pair is checked twice:

1. against the template and the limits, with Tm computed by primer3-py;
2. by Primer3 itself, given the two primers, which accepts or rejects the pair.

The chemistry and the primer limits are the same in both tools. Each limits
hairpins with its own model: PrimerDesign at the annealing temperature (55 °C),
Primer3 at 47 °C. For dimers PrimerDesign limits dG
and Primer3 a structure Tm, so Primer3 keeps its defaults.

    python benchmarks/verify_primer3.py
"""

import collections
import random
import re

import primer3
import primerdesign

CHEM = {"k_mm": 50.0, "mg_mm": 1.5, "dntp_mm": 0.8, "dna_nm": 250.0}
TM = {"mv_conc": 50.0, "dv_conc": 1.5, "dntp_conc": 0.8, "dna_conc": 250.0,
      "tm_method": "santalucia", "salt_corrections_method": "owczarzy"}
LIMITS = {
    "PRIMER_MIN_SIZE": 18, "PRIMER_OPT_SIZE": 20, "PRIMER_MAX_SIZE": 25,
    "PRIMER_MIN_TM": 57.0, "PRIMER_OPT_TM": 60.0, "PRIMER_MAX_TM": 63.0,
    "PRIMER_MIN_GC": 20.0, "PRIMER_MAX_GC": 80.0, "PRIMER_MAX_POLY_X": 4,
    "PRIMER_GC_CLAMP": 1, "PRIMER_OPT_GC_PERCENT": 50.0,
    "PRIMER_PAIR_MAX_DIFF_TM": 3.0, "PRIMER_MAX_NS_ACCEPTED": 0,
    "PRIMER_PRODUCT_SIZE_RANGE": [[100, 300]],
    "PRIMER_SALT_MONOVALENT": 50.0, "PRIMER_SALT_DIVALENT": 1.5,
    "PRIMER_DNTP_CONC": 0.8, "PRIMER_DNA_CONC": 250.0,
    "PRIMER_TM_FORMULA": 1, "PRIMER_SALT_CORRECTIONS": 2,
}
# Rounding allowance: the two Tm implementations differ by up to 0.19 °C.
TM_SLACK = 0.2


def reverse_complement(sequence):
    return sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))


def longest_run(sequence):
    return max(len(m.group()) for m in re.finditer(r"A+|C+|G+|T+", sequence))


def templates():
    """Random templates with 30 to 70 % GC, 500 to 5000 bp."""
    for seed in range(300):
        rng = random.Random(seed)
        gc = (0.3, 0.4, 0.5, 0.6, 0.7)[seed % 5]
        length = (500, 1000, 2000, 5000)[seed // 5 % 4]
        weights = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
        yield "".join(rng.choices("ACGT", weights, k=length))


def main():
    session = primerdesign.ThermoSession(**CHEM)
    count = collections.Counter()
    violations = collections.Counter()
    rejections = collections.Counter()
    differences = []
    strongest = collections.defaultdict(float)
    for template in templates():
        count["templates"] += 1
        design = session.design(template, product_size=(100, 300), num_return=5)
        count["without pairs"] += not design["pairs"]
        for pair in design["pairs"]:
            count["pairs"] += 1
            left, right = pair["left"], pair["right"]
            start, end = pair["left_start"], pair["right_start"] + len(right)
            if template[start:start + len(left)] != left:
                violations["left primer is not at its position"] += 1
            if reverse_complement(template[pair["right_start"]:end]) != right:
                violations["right primer is not at its position"] += 1
            if end - start != pair["product_size"] or not 100 <= end - start <= 300:
                violations["product size"] += 1
            tms = []
            for side, primer in (("left", left), ("right", right)):
                tm = primer3.calc_tm(primer, **TM)
                tms.append(tm)
                differences.append(abs(tm - pair[f"{side}_tm"]))
                if not 57.0 - TM_SLACK <= tm <= 63.0 + TM_SLACK:
                    violations["primer3 Tm outside 57-63"] += 1
                if not 18 <= len(primer) <= 25:
                    violations["length"] += 1
                if not 20 <= 100 * sum(c in "GC" for c in primer) / len(primer) <= 80:
                    violations["GC content"] += 1
                if longest_run(primer) > 4:
                    violations["homopolymer"] += 1
                if primer[-1] not in "GC":
                    violations["GC clamp"] += 1
            if abs(tms[0] - tms[1]) > 3.0 + TM_SLACK:
                violations["Tm difference"] += 1
            for name, result in (
                    ("hairpin", primer3.calc_hairpin(left, **thal())),
                    ("hairpin", primer3.calc_hairpin(right, **thal())),
                    ("self-dimer", primer3.calc_homodimer(left, **thal())),
                    ("self-dimer", primer3.calc_homodimer(right, **thal())),
                    ("cross-dimer", primer3.calc_heterodimer(left, right, **thal()))):
                if result.structure_found:
                    strongest[name] = max(strongest[name], result.tm)

            verdict = primer3.design_primers(
                {"SEQUENCE_TEMPLATE": template, "SEQUENCE_PRIMER": left,
                 "SEQUENCE_PRIMER_REVCOMP": right},
                dict(LIMITS, PRIMER_TASK="generic", PRIMER_EXPLAIN_FLAG=1,
                     PRIMER_PICK_ANYWAY=0))
            # Not the check_primers task: it returns, and calls ok, pairs that
            # break a pair limit.
            if verdict.get("PRIMER_PAIR_NUM_RETURNED", 0) == 1:
                count["accepted"] += 1
            else:
                reasons = [f"{key.split('_')[1].lower()}: {value}"
                           for key, value in verdict.items() if key.endswith("_EXPLAIN")]
                rejections["; ".join(reasons)] += 1

    print(f"primer3-py {primer3.__version__}: {count['templates']} templates, "
          f"{count['pairs']} pairs from PrimerDesign, "
          f"{count['without pairs']} templates without pairs")
    print(f"Accepted by Primer3: {count['accepted']} of {count['pairs']}")
    print(f"Limit violations found independently: {sum(violations.values())} {dict(violations)}")
    differences.sort()
    print(f"Tm difference, °C: median {differences[len(differences) // 2]:.3f}, "
          f"max {differences[-1]:.3f}")
    print("Highest structure Tm by primer3, °C (its default limit is 47): "
          + ", ".join(f"{k} {v:.1f}" for k, v in sorted(strongest.items())))
    for reason, n in rejections.most_common(10):
        print(f"  rejected {n}: {reason}")


def thal():
    return {k: v for k, v in TM.items() if k not in ("tm_method", "salt_corrections_method")}


if __name__ == "__main__":
    main()
