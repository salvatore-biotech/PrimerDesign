# PrimerDesign and Primer3: measurements

Timings measured on 1 January 2027 with `benchmarks/compare_primer3.py`: PrimerDesign
0.1.0 with the GC clamp and the optimal GC % added after that release, and primer3-py 2.4.0, Python 3.13, one shared x86_64 virtual machine with
4 cores. Timings on a shared machine are noisy: read them as orders of
magnitude. primer3-py is used only as a black box.

```sh
pip install "primer3-py>=2.4.0"
cd crates/primerdesign-bindings && maturin build --release   # then pip install the wheel
cd ../.. && cargo build --release      # the library section runs the command-line program
python benchmarks/compare_primer3.py
```

## Melting temperature against measurements

All 678 measured Tm values of Tables 1 and 4 of Owczarzy et al. (2008), 10 to
30 bp, total strand concentration 2 µM. Errors are |predicted − measured|.

| Tool | Buffers | Points | Mean error °C | Median | 95th percentile | Bias |
|---|---|---:|---:|---:|---:|---:|
| PrimerDesign | with Mg²⁺ | 618 | 1.57 | 1.39 | 3.83 | +1.16 |
| PrimerDesign | monovalent only | 60 | 1.09 | 0.86 | 2.59 | +0.40 |
| primer3-py, `santalucia` salt correction (default) | with Mg²⁺ | 618 | 4.10 | 2.75 | 11.39 | +3.73 |
| primer3-py, `santalucia` salt correction (default) | monovalent only | 60 | 1.10 | 0.80 | 2.64 | +0.47 |
| primer3-py, `owczarzy` salt correction | with Mg²⁺ | 618 | 1.62 | 1.46 | 3.88 | +1.21 |
| primer3-py, `owczarzy` salt correction | monovalent only | 60 | 1.89 | 1.65 | 4.57 | +1.63 |

How to read it:

- With Mg²⁺, PrimerDesign and Primer3 set to `owczarzy` are equivalent. The
  large difference is only against Primer3's default salt correction.
- With monovalent salts only, PrimerDesign and Primer3's default are
  equivalent too: a slightly lower mean and 95th percentile, a slightly higher
  median. PrimerDesign uses the SantaLucia & Hicks (2004) entropy correction
  here (`--monovalent-salt owczarzy` selects the Owczarzy 2004 equation, which
  is further from these values). That default was chosen after comparing the two
  equations on these same buffers, only 60 points from 12 sequences.
- This data set is **not independent**: the salt equation PrimerDesign uses for
  Mg²⁺ was fitted by the same authors on these measurements. It shows that the
  model is implemented faithfully more than it shows that it generalizes.

A separate script, `benchmarks/validate_primer3.py`, compares the two on 2000
random oligos of 18 to 30 nt (250 nM DNA, 50 mM K⁺, with and without 1.5 mM Mg²⁺
and 0.8 mM dNTP, Owczarzy correction in both): the Tm values differ by at most
0.19 °C (median 0.03 °C).

The errors here are for the full prediction from the sequence. The smaller
0.61 °C quoted in the technical notes tests the salt correction alone, starting
from the measured Tm in 1 M salt.

## Single calculations

µs per call, one thread, called from Python, with the same salts, strand
concentration and temperature (37 °C) in both tools. Primer3 keeps its default
salt correction. The work is not identical: PrimerDesign's dynamic programming
pairs Watson-Crick bases only (no G·T pairs in helices), and these Python calls
return just ΔG, while primer3-py returns a result object.

| Calculation | PrimerDesign | primer3-py |
|---|---:|---:|
| Tm, 20 nt, reused object | 0.32 | 0.35 |
| Tm, 20 nt, one-off function | 0.62 | 1.82 |
| Hairpin, 20 nt | 13.8 | 21.9 |
| Self-dimer, 20 nt | 34.7 | 142.6 |
| Hairpin, 25 nt | 25.3 | 44.0 |
| Self-dimer, 25 nt | 67.2 | 317.9 |
| Hairpin, 36 nt | 66.4 | 141.8 |
| Self-dimer, 36 nt | 199.0 | 978.9 |

Tm with a reused object is the closest row: a fraction of a microsecond either
way, and on a busy machine the two can swap places.

## Whole design

Product 100 to 300 bp, 5 pairs, primer length, Tm, GC, GC clamp (1),
homopolymer (4) and salt limits set to the same values, and returned pairs at least 3 nt apart at each
3' end in both; median of 5 random templates per size. The
penalty functions and the structure thresholds are each tool's own.

| Template | Tool | Time ms | Pairs returned | Peak memory MB |
|---|---|---:|---:|---:|
| 1 kb | PrimerDesign, 1 thread | 7 | 25/25 | 22 |
| 1 kb | PrimerDesign, 4 threads | 4 | 25/25 | 21 |
| 1 kb | primer3-py (single-threaded) | 11 | 25/25 | 23 |
| 10 kb | PrimerDesign, 1 thread | 24 | 25/25 | 27 |
| 10 kb | PrimerDesign, 4 threads | 12 | 25/25 | 31 |
| 10 kb | primer3-py (single-threaded) | 44 | 25/25 | 28 |
| 100 kb | PrimerDesign, 1 thread | 223 | 25/25 | 81 |
| 100 kb | PrimerDesign, 4 threads | 113 | 25/25 | 99 |
| 100 kb | primer3-py (single-threaded) | 375 | 25/25 | 81 |

Primer3 ran with its default thermodynamic alignment checks and its default
`santalucia` salt correction (PrimerDesign uses Owczarzy when there is Mg²⁺, so
the Tm filter passes slightly different candidates). Peak memory includes Python
with both modules loaded.

PrimerDesign rejects hairpins still formed at the annealing temperature (55 °C
by default), Primer3 those above 47 °C, each with its own model. Given the pairs
PrimerDesign picks on 300 random templates, Primer3 accepts 1099 of 1500 and
rejects the others for a hairpin (`benchmarks/verify_primer3.py`); with a
47 °C limit in PrimerDesign it accepts 1298. The next section shows
what that stricter limit costs on primers that work.

PrimerDesign folds hairpins and self-dimers only for the primers of pairs it
actually reaches. A test compares its pairs with those of an exhaustive search.

## Primers tested at the bench

3549 published qPCR pairs with their outcome, all annealed at 60 °C: 2504 for
rice (Caldana et al. 2007) and 1045 for *Medicago truncatula* (Kakar et al.
2008). Share of the working pairs (3348) that each hairpin filter rejects:

| Filter | Rice | Medicago |
|---|---:|---:|
| Primer3, 47 °C (its default) | 40.5 % | 23.2 % |
| PrimerDesign, 47 °C (earlier default) | 30.8 % | 15.1 % |
| PrimerDesign, annealing temperature (default) | 12.6 % | 4.4 % |

PrimerDesign rows count its whole hairpin filter, including the rejection of
hairpins below −3 kcal/mol at 37 °C in 1 M Na⁺.

Mean PCR efficiency (1 = doubling per cycle) of the working pairs, by the
melting temperature PrimerDesign gives their most stable hairpin:

| Hairpin | Rice | Medicago |
|---|---:|---:|
| below 47 °C | 0.751 (n = 1633) | 0.774 (839) |
| 47 to 55 °C | 0.739 (445) | 0.767 (107) |
| above 55 °C | 0.721 (281) | 0.764 (42) |

How to read it:

- Between 47 and 55 °C the loss is about one point and not significant in either
  set (p = 0.16 and 0.59). Above 55 °C it is three points in rice (p = 0.01) and
  not detectable in Medicago.
- 93 working rice pairs pass here although Primer3 puts their hairpin above
  57 °C; their mean efficiency is lower, 0.708. There Primer3's model sees
  something this one misses.
- No filter separates the 201 pairs that failed from the others (area under the
  ROC curve 0.4 to 0.58, 0.5 being chance). Many failures had other causes, such
  as genes not expressed in the sample.
- The pairs had passed the design rules of their authors, so they say little
  about very bad primers. Only one annealing temperature was tested.

GC clamp, homopolymers and GC %, on the same pairs (`ok` only):

| Filter | Rice pairs rejected | Medicago pairs rejected |
|---|---:|---:|
| GC clamp 1 on both primers (default) | 85.3 % | 77.2 % |
| GC clamp 2 | 96.3 % | 94.1 % |
| No run longer than 4 (default) | 6.3 % | 0 % |
| No run longer than 3 | 28.6 % | 0 % |

- Judging by the sequences, the authors did not require a clamp: a random primer pair
  lacks it about three times in four. Pairs with the clamp were 1.5 (rice) and
  2.2 (Medicago) points more efficient, and it did not separate failed pairs from
  working ones. It is a conventional design rule, not one these data call for:
  `--gc-clamp 0` turns it off when a template leaves few candidates.
- Runs of 5 or more cost no efficiency in rice; Medicago has no run above 3.
- Distance from 50 % GC goes with a slightly lower efficiency (rank correlation
  −0.04 and −0.08): the optimum has a small weight, 0.05 per percentage point.

Primer dimers: on 319 pairs checked on gels (Johnston et al. 2019; 52 with a
dimer) the most stable duplex holding a 3' end separates the two groups with an
area under the curve of 0.84. The default limit of −6 kcal/mol catches about a
third of them. The limits on dimers and the Tm window were left unchanged: these
data gave no clear reason to move them.

## Hairpins against measured melting temperatures

Mean error in °C on perfect-stem hairpins (Ke et al. 2025):

| Data | n | PrimerDesign | Primer3 |
|---|---:|---:|---:|
| Optical melting | 93 | 8.1 | 10.2 |
| Array Melt, calibrated on optical melting | 7880 | 5.6 | 5.9 |

Two loop terms of PrimerDesign were calibrated on these Array Melt data, so that
row is not independent. Hairpins with bulges or mismatches come out about 14 °C
too stable on Array Melt, and about 19 °C in Primer3.

## Design with a qPCR probe

Same settings, plus an internal probe of 18 to 30 nt, Tm 65 to 73 °C (best
69), GC 30 to 80 %, no run longer than 4 and no G at the 5' end in both tools.
PrimerDesign also asks for at least as many C as G, its default, and picks the
strand of the probe that satisfies it.

| Template | Tool | Time ms | Pairs returned | Peak memory MB |
|---|---|---:|---:|---:|
| 1 kb | PrimerDesign, 1 thread | 15 | 25/25 | 21 |
| 1 kb | PrimerDesign, 4 threads | 12 | 25/25 | 22 |
| 1 kb | primer3-py (single-threaded) | 109 | 25/25 | 24 |
| 10 kb | PrimerDesign, 1 thread | 54 | 25/25 | 27 |
| 10 kb | PrimerDesign, 4 threads | 29 | 25/25 | 31 |
| 10 kb | primer3-py (single-threaded) | 199 | 25/25 | 35 |
| 100 kb | PrimerDesign, 1 thread | 442 | 25/25 | 87 |
| 100 kb | PrimerDesign, 4 threads | 194 | 25/25 | 95 |
| 100 kb | primer3-py (single-threaded) | 1028 | 25/25 | 148 |

## Larger requests

The same settings as the whole design, asking for 20, 50 or 100 pairs, one
thread. The "pairs returned" column is the total over the 5 templates.

| Template | Pairs asked | PrimerDesign ms | primer3-py ms | Pairs returned (PrimerDesign / primer3-py) |
|---:|---:|---:|---:|---:|
| 1 kb | 20 | 54 | 32 | 100 / 100 |
| 1 kb | 50 | 86 | 81 | 250 / 250 |
| 1 kb | 100 | 128 | 185 | 500 / 500 |
| 10 kb | 20 | 60 | 76 | 100 / 100 |
| 10 kb | 50 | 90 | 125 | 250 / 250 |
| 10 kb | 100 | 96 | 207 | 500 / 500 |
| 100 kb | 20 | 240 | 464 | 100 / 100 |
| 100 kb | 50 | 305 | 566 | 250 / 250 |
| 100 kb | 100 | 317 | 784 | 500 / 500 |

On a 1 kb template Primer3 is faster for 20 and 50 pairs (barely for 50). For 20
and 50
PrimerDesign still chooses among the 500 best valid pairs, each checked
for dimers.

## Design with a mispriming library

Libraries of random 1 kb sequences, 10 or 100 of them, maximum score 12 in both
tools. primer3-py is timed inside a running Python; PrimerDesign is timed as a
whole command, program start and file reading included.

| Library | Template | PrimerDesign ms | primer3-py ms | Pairs (PrimerDesign / primer3-py) |
|---:|---:|---:|---:|---:|
| 10 kb | 1 kb | 13 | 28 | 25 / 25 |
| 10 kb | 10 kb | 34 | 66 | 25 / 25 |
| 100 kb | 1 kb | 23 | 163 | 25 / 25 |
| 100 kb | 10 kb | 43 | 268 | 25 / 25 |

Random libraries reject few primers. Real repeat libraries were not measured.

## Not measured

- PCR success of primers designed by this program: the pairs above were designed
  by others.
- Design quality on real genomes.
- Templates, products and libraries other than the sizes above.

## Published figures about Primer3

- Kõressaar & Remm (2007) reported that their changes brought Primer3's mean Tm
  error on 15 to 30 nt oligos from 11.7 °C to 1.37 °C, as summarized in
  [Kõressaar's thesis](https://dspace.ut.ee/server/api/core/bitstreams/0de285f9-7f67-4f7f-be7f-ed43f0130f3a/content).
- [Untergasser et al. (2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3424584)
  counted, as of 2012, over 7 000 citations of the original paper and more than 25
  tools and web services built on Primer3.
- [Johnston et al. (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6338771/)
  compared dimer predictors, Primer3 2.3.7 among them, on over 300 primer pairs.

We found no published benchmark of Primer3's whole-design runtime.
