<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo-dark.png">
    <img src="docs/logo.png" width="220" alt="PrimerDesign logo: a DNA helix with a forward and a reverse primer">
  </picture>
</p>

# PrimerDesign

**PCR primer design in Rust: one engine for the command line, Python,
WebAssembly and the desktop.**

![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)
![Rust 1.85+](https://img.shields.io/badge/rust-1.85%2B-orange)
![Status: early release](https://img.shields.io/badge/status-0.1%20early-yellow)

Website: [salvatore-biotech.online](https://salvatore-biotech.online)

PrimerDesign is a clean-room implementation written from the scientific
literature (some parameter tables were transcribed via seqfold, MIT). It contains
no Primer3 code or data, and you can use it under a permissive license, also
inside commercial software.

> **Version 0.1.** The models are checked against published measurements. Primers
> designed by this software have not been tested at the bench yet
> ([work in progress](#work-in-progress)).

## Why PrimerDesign instead of Primer3

[Primer3](https://doi.org/10.1093/nar/gks596) is the established tool. These are
the reasons to choose PrimerDesign, each with what it rests on. Details and
method are in [docs/benchmarks.md](docs/benchmarks.md); Primer3 was run as
primer3-py 2.4.0.

### 1. It throws away fewer working primers because of hairpins

We ran 3549 published qPCR primer pairs with known outcome through both hairpin
filters: rice ([Caldana et al. 2007](https://doi.org/10.1186/1746-4811-3-7)) and
*Medicago truncatula*
([Kakar et al. 2008](https://doi.org/10.1186/1746-4811-4-18)). Share of the 3348
**working** pairs that each filter would have rejected (lower is better):

| Hairpin filter | Rice | Medicago |
|---|---:|---:|
| Primer3, default (47 °C) | 40.5 % | 23.2 % |
| PrimerDesign with the limit at the same 47 °C | 30.8 % | 15.1 % |
| **PrimerDesign, default (Taq: 55 °C)** | **12.6 %** | **4.4 %** |

PrimerDesign rows count its whole hairpin filter, including the rejection of
hairpins below −3 kcal/mol at 37 °C in 1 M Na⁺. The table is about hairpins
only: the default GC clamp is a separate rule that most of these pairs were not
designed for ([details](docs/benchmarks.md#primers-tested-at-the-bench)), and
`--gc-clamp 0` turns it off.

Working pairs with a hairpin melting between 47 and 55 °C were about one point
less efficient than those below 47 °C (not statistically significant: p = 0.16
in rice, 0.59 in *Medicago*). Above 55 °C the loss was three points in rice
(p = 0.01) and not detectable in *Medicago*.

What this does not mean: **neither tool predicts which pairs will fail.** No
hairpin filter, ours or Primer3's, separated the 201 failed pairs from the rest
(area under the ROC curve 0.4 to 0.58, where 0.5 is chance). The default limit
was also chosen by looking at these data, all annealed at 60 °C, and Primer3's
limit is a setting that can be raised too.

### 2. A permissive license

MIT or Apache-2.0, also inside commercial software. Primer3 is GPL-2.0-or-later
([its manual](https://primer3.ut.ee/primer3web_help.htm), which also gives the
47 °C default).

### 3. Speed

primer3-py against PrimerDesign on one thread of the same 4-core shared machine.
Measured on 1 January 2027 with the current defaults. Medians of 5 random templates per size: read them as orders of
magnitude.

| | PrimerDesign | Primer3 |
|---|---:|---:|
| Design, 1 kb template | **7 ms** | 11 ms |
| Design, 100 kb template | **223 ms** (113 ms on 4 threads) | 375 ms |
| Design with qPCR probe, 100 kb | **442 ms** | 1028 ms |
| Design with a 100 kb random mispriming library, 10 kb template | **43 ms** | 268 ms |
| 100 pairs, 10 kb template | **96 ms** | 207 ms |
| Hairpin / self-dimer, 25 nt | **25 / 67 µs** | 44 / 318 µs |

Design times use each tool's own structure filters. In the last row the work is
not identical: PrimerDesign pairs Watson-Crick bases only and returns just ΔG,
primer3-py a full result object. The cases where Primer3 is faster are under [work in progress](#work-in-progress).

### 4. Accurate Tm with magnesium out of the box

Mean error on 618 melting temperatures measured in Mg²⁺ buffers
([Owczarzy et al. 2008](https://doi.org/10.1021/bi702363u)): **1.57 °C** for
PrimerDesign, 4.10 °C for Primer3 with its default salt correction. Primer3 set
to the `owczarzy` correction does as well (1.62 °C). The equation was fitted by
its authors on these same data, so this shows a correct default, not an
independent validation. Without Mg²⁺ the two defaults are level (1.09 against
1.10 °C, 60 points).

### 5. Hairpin melting temperatures closer to measurements

Mean error on hairpins with a perfect stem
([Ke et al. 2025](https://doi.org/10.1038/s41467-025-60455-4)):

| Data | Hairpins | PrimerDesign | Primer3 |
|---|---:|---:|---:|
| Optical melting | 93 | **8.1 °C** | 10.2 °C |
| Array Melt, calibrated on optical melting | 7880 | **5.6 °C** | 5.9 °C |

Two loop terms of PrimerDesign were fitted on the Array Melt data and checked on
some of the optical melts, so neither row is fully independent; on Array Melt the
margin is small. Both tools still have errors of several degrees.

## What was done

- **Written from the literature.** Clean-room Rust implementation with no Primer3
  code or data. The base nearest-neighbor parameters are the published ones of
  [SantaLucia & Hicks (2004)](https://doi.org/10.1146/annurev.biophys.32.110601.141800),
  the same family Primer3 builds on: the difference is not better physics in the
  base model. Salt corrections are from
  [Owczarzy 2004](https://doi.org/10.1021/bi034621r),
  [2008](https://doi.org/10.1021/bi702363u) and SantaLucia & Hicks.
- **Corrected against measurements.** The hairpin limit now follows the
  annealing temperature. Two terms that are not in the published model were added
  for 4-base loops, fitted on measured melting temperatures
  ([Ke et al. 2025](https://doi.org/10.1038/s41467-025-60455-4)): +1.0 kcal/mol
  for special tetraloops closed by A·T, −1.0 kcal/mol for loops whose first and
  last bases are G·C or C·G.
- **Strict primer quality, as Primer-BLAST measures it.** In the app and with
  `--strict` or `--qpcr`, Tm limits hold at Primer-BLAST's own conditions, each
  primer has at most 3 G/C in its last five bases, and self-complementarity is at
  most 4, or 2 at the 3' end (Primer3's defaults are 8 and 3). The same criteria
  rank the pairs, so a unique pair is not picked at the expense of its quality.
- **Unique in the genome.** Good thermodynamics do not make a primer pair unique.
  Give a reference FASTA (`--reference`, or *Reference genome* in the app) and
  every pair that could amplify something else is dropped, the criterion of
  Primer-BLAST ([Ye et al. 2012](https://doi.org/10.1186/1471-2105-13-134)): a
  site counts when it has at most 1 mismatch in the last 5 bases at the 3' end and
  at most 4 in all (`--max-mismatches`), or 5 if BLAST would report it with
  Primer-BLAST's settings (an exact run of 7 bases and a local score of at least 12
  on the human genome, 11 on its transcripts: a rule that predicted every one of
  70,000 sites checked with BLAST+ 2.12). A pair is dropped when two such sites, of
  either primer, face each other within 4000 bp; on transcripts (`--transcripts`)
  only splice variants of one gene are allowed. Checked with BLAST+ itself, none of
  the 30 pairs designed on the mRNAs of MMP9, TP53, IL6, MMP2, LDHA and ACTB has a
  product in another place of the genome or in another gene's transcripts. Of 30 pairs
  from Primer3 on the same templates with similar settings, 1 has none. With the
  stricter qPCR rules the app finds 25 pairs on them (5 on four genes, 3 and 2 on
  LDHA and ACTB, which have many pseudogenes), again none with such a product. The search
  compares every position on both strands, so it cannot miss a site, and needs no
  index: on the whole human genome (hg38, 3.1 Gb) a design takes 10 to 40 s for
  most genes, file reading included, with 1.1 GB of memory on 4 cores; on *E. coli* 0.04 s. Primer3
  does not search a genome.
- **Primers at exon junctions.** For qPCR on cDNA, ask that a primer span an
  exon-exon junction (at least 7 bases 5' of it and 4 bases 3', both settable) or
  that a long intron lie between the primers (at least 1000 bp, settable). These
  are the two kinds of criterion of Primer-BLAST
  ([Ye et al. 2012](https://doi.org/10.1186/1471-2105-13-134)); the numbers are
  PrimerDesign's defaults. The second is the weaker one, because a fast
  polymerase can cross a short intron
  ([Bustin & Huggett 2017](https://doi.org/10.1016/j.bdq.2017.11.001)). The app
  finds the junctions from a RefSeq or Ensembl accession (only the accession is
  sent), a GFF3 or GenBank file, or a typed list (`--annotation` and `--junctions`
  on the command line). The rule is never relaxed to find pairs.
- **Human and *E. coli* built in.** At its first start the desktop app downloads
  from NCBI the human genome (GRCh38 *no-alt analysis set*, 873 MB), the human
  RefSeq transcripts (GRCh38.p14, 136 MB) and *E. coli* K-12 MG1655 (ASM584v2),
  checks each against a stored fingerprint and keeps them in compact files (775 MB
  and 186 MB for human), so they are never downloaded again. With *Human* a pair
  is checked against the genome and the transcripts; until the transcripts have
  arrived, against the genome alone, and the results say so. In Primer-BLAST the
  other splice variants of your own gene still appear unless *Allow splice
  variants* is ticked. An interrupted download resumes; *Stop* cancels it. Any
  other genome can be given as FASTA.
- **Other published methods:** DMSO correction after
  [von Ahsen et al. 2001](https://doi.org/10.1093/clinchem/47.11.1956), repeat
  masking after [Kõressaar et al. 2018](https://doi.org/10.1093/bioinformatics/bty036),
  mispriming alignment after
  [Smith & Waterman 1981](https://doi.org/10.1016/0022-2836(81)90087-5), multiplex
  optimization (SADDLE, library only) after
  [Xie et al. 2022](https://doi.org/10.1038/s41467-022-29500-4).
- **Checked.** Tests against published values and Biopython; pair selection is
  compared with an exhaustive search; Primer3 is used only as an external black
  box in the benchmark scripts.
- **Built to be embedded.** No global state, the same result with any number of
  threads, Python module that releases the GIL, WebAssembly bindings, command
  line and desktop app, qPCR probes and mispriming libraries.

## Quick start

Download one file from the [latest release](https://github.com/salvatore-biotech/PrimerDesign/releases/latest),
open it, paste a sequence and press **Design primers**. Nothing to install.

- **Windows 10 and 11:** download
  [PrimerDesign-windows-x64.exe](https://github.com/salvatore-biotech/PrimerDesign/releases/latest/download/PrimerDesign-windows-x64.exe)
  and double-click it. If "Windows protected your PC" appears, choose *More info*,
  then *Run anyway*.
- **macOS, Apple Silicon and Intel:** download
  [PrimerDesign-macos-universal.zip](https://github.com/salvatore-biotech/PrimerDesign/releases/latest/download/PrimerDesign-macos-universal.zip),
  double-click it to extract the app and open the app. macOS blocks it the first
  time: go to *System Settings > Privacy & Security* and choose *Open Anyway*.
- **Linux, x86-64:** download
  [PrimerDesign-linux-x86_64.AppImage](https://github.com/salvatore-biotech/PrimerDesign/releases/latest/download/PrimerDesign-linux-x86_64.AppImage),
  then in the download folder:

  ```sh
  chmod +x PrimerDesign-linux-x86_64.AppImage
  ./PrimerDesign-linux-x86_64.AppImage
  ```

The warnings appear because the app is not signed with a paid Apple or Microsoft
certificate.

### Command line

You need [Rust](https://rustup.rs) 1.85 or later. From a copy of this repository:

```sh
cargo install --path crates/primerdesign-cli
primerdesign design template.fa --num-return 5
```

```sh
primerdesign design template.fa --qpcr                  # qPCR starting values, adapt the salts to your mix
primerdesign design template.fa --gc-clamp 2 --max-poly-x 3 --opt-gc 50
primerdesign design template.fa --probe                 # primers and qPCR probe
primerdesign design template.fa --mispriming-library repeats.fa
primerdesign design template.fa --reference genome.fa.gz # drop pairs that amplify elsewhere
primerdesign design template.fa --reference genome.fa.gz --transcripts rna.fna.gz # and in other genes' RNA
primerdesign tm ACGTTGCAAGGCTAACGT --ta 55
primerdesign thal PRIMER1 PRIMER2 --mode end3           # dimers and hairpins
primerdesign melt SEQUENCE --from 70 --to 100 --step 0.5
primerdesign mask build counts.txt --k 11 --out 11.list # repeat masking
```

Input can be FASTA, JSON or Boulder-IO (a subset of Primer3's tags).

### Python

```sh
pip install maturin
cd crates/primerdesign-bindings
maturin build --release      # then pip install the wheel it prints
```

```python
import primerdesign

primerdesign.calc_tm("AGCGGATAACAATTTCACAC", mg_mm=2.0)

session = primerdesign.ThermoSession(dmso_pct=5.0)
result = session.design(template, product_size=(100, 300), num_return=5, probe=True)
for pair in result["pairs"]:
    print(pair["left"], pair["right"], pair["product_size"])
```

### WebAssembly

```sh
cargo build --release -p primerdesign-bindings --features wasm --target wasm32-unknown-unknown
wasm-bindgen --target nodejs --out-dir pkg target/wasm32-unknown-unknown/release/primerdesign_bindings.wasm
```

### Desktop app

A [Tauri](https://tauri.app) app with an English interface: paste a sequence and
get the primer pairs with amplicon map, hairpin and dimer views and melting
curves, with optional qPCR probes and a mispriming library. One tick fills in
starting values for qPCR (product 70 to 150 bp, Tm 59/60/61 °C, GC 40/50/60 %,
3 mM Mg²⁺): **adapt Mg²⁺, salts and dNTP to your master mix.** Results are exported
as CSV, TSV, FASTA or PDF. Everything runs on your computer.

To download and open it, see the [quick start](#quick-start). The files are built
from this repository by [GitHub Actions](.github/workflows/desktop.yml).

On Windows the app uses Microsoft's WebView2, which is part of Windows 11 and of
up-to-date Windows 10; if it is missing, the app says where to get it. On Linux
it needs a distribution from 2022 or later (glibc 2.35).

![The desktop app: designed pairs and the amplicon map](docs/gui.png)

To build it yourself:

```sh
# Ubuntu 24.04: apt install libwebkit2gtk-4.1-dev libgtk-3-dev librsvg2-dev
cd gui/src-tauri && cargo run --release
```

## What is inside

| Crate | Content |
|---|---|
| `primerdesign-core` | Sequences, targets, chemistry, settings |
| `primerdesign-thermo` | Nearest-neighbor duplexes, salt and cosolvent corrections, melting curves |
| `primerdesign-dp` | Hairpins and dimers with bulges, internal loops and multiloops |
| `primerdesign-masker` | k-mer repeat masking, SNPs, off-target amplicons in a genome |
| `primerdesign-engine` | Candidate and pair selection; SADDLE multiplex optimization (library only) |
| `primerdesign-cli` | The `primerdesign` command |
| `primerdesign-bindings` | Python and WebAssembly |

## Development

```sh
cargo test
cargo clippy --all-targets -- -D warnings
cargo bench -p primerdesign-benchmarks
```

## References

- SantaLucia J. & Hicks D. (2004). [*Annu. Rev. Biophys. Biomol. Struct.* 33:415](https://doi.org/10.1146/annurev.biophys.32.110601.141800).
- Owczarzy R. et al. (2004). [*Biochemistry* 43:3537](https://doi.org/10.1021/bi034621r).
- Owczarzy R. et al. (2008). [*Biochemistry* 47:5336](https://doi.org/10.1021/bi702363u).
- von Ahsen N. et al. (2001). [*Clin. Chem.* 47:1956](https://doi.org/10.1093/clinchem/47.11.1956).
- Kõressaar T. et al. (2018). [*Bioinformatics* 34:1937](https://doi.org/10.1093/bioinformatics/bty036).
- Ye J. et al. (2012). [*BMC Bioinformatics* 13:134](https://doi.org/10.1186/1471-2105-13-134) (Primer-BLAST).
- Smith T.F. & Waterman M.S. (1981). [*J. Mol. Biol.* 147:195](https://doi.org/10.1016/0022-2836(81)90087-5).
- Xie N.G. et al. (2022). [*Nat. Commun.* 13:1881](https://doi.org/10.1038/s41467-022-29500-4).
- Untergasser A. et al. (2012). [*Nucleic Acids Res.* 40:e115](https://doi.org/10.1093/nar/gks596) (Primer3).
- Caldana C. et al. (2007). [*Plant Methods* 3:7](https://doi.org/10.1186/1746-4811-3-7).
- Kakar K. et al. (2008). [*Plant Methods* 4:18](https://doi.org/10.1186/1746-4811-4-18).
- Johnston A.D. et al. (2019). [*Sci. Rep.* 9:209](https://doi.org/10.1038/s41598-018-36612-9).
- Ke Y. et al. (2025). [*Nat. Commun.* 16](https://doi.org/10.1038/s41467-025-60455-4), data: [GreenleafLab/nnn_paper](https://github.com/GreenleafLab/nnn_paper).

## License

Licensed under either [Apache-2.0](LICENSE-APACHE) or [MIT](LICENSE-MIT), at
your option. Third-party data and fonts are credited in
[THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).

Unless you state otherwise, any contribution you submit for inclusion in this
project is dual licensed as above, without additional terms.

## Work in progress

- **Not yet tested at the bench:** the published pairs above were designed by
  others.
- **Agreement with Primer3:** on 300 random templates Primer3 accepts 1099 of the
  1500 pairs chosen here and rejects the other 401 for a hairpin. About half of
  that comes from its stricter limit, the rest from the different hairpin model:
  with our limit at 47 °C (`--max-hairpin-tm 47`) it accepts 1298.
- **Q5 and Phusion presets:** the hairpin limit follows the annealing
  temperature, 60 to 63 °C there. The data above do not support limits above
  55 °C; use `--max-hairpin-tm 55`.
- **Very stable hairpins:** 93 working rice pairs that we accept, with a hairpin
  above 57 °C for Primer3, were somewhat less efficient (0.71 against about 0.75).
- **Hairpins with bulges or mismatches** come out about 14 °C too stable
  (Primer3 about 19 °C), on Array Melt data.
- **Primer dimers:** the default limit catches about a third of the dimers seen
  on gels ([Johnston et al. 2019](https://doi.org/10.1038/s41598-018-36612-9)).
- **GC clamp:** on by default by convention. On the pairs above it goes with one
  or two points more efficiency but does not predict failures.
- **Speed:** on a 1 kb template Primer3 is faster when 20 or 50 pairs are asked
  (32 against 54 ms, 81 against 86 ms). Requests that cannot be met on long
  templates can take tens of seconds.
- **Coverage:** only part of Primer3's options and tags; templates up to 1 Mb;
  mispriming libraries take oligos up to 63 nt; GenomeTester4 `.list` files
  cannot be read yet; probes are not checked against `--reference` or k-mer masks.
- **Large requests** may not return the provably best set
  (`selection_optimal` is then false).
- **No G·T pairs** inside helices, so structures that rely on them are missed.
- **Bench data** cover one annealing temperature (60 °C) and primers that had
  already passed their authors' design rules.
- **Genome check:** sites with insertions or deletions are not searched. Primer-BLAST
  counts up to 5 mismatches; here, of the sites with 5 only those
  that BLAST reports count (`--no-blast` ignores them too): all of them would reject
  nearly every pair by chance in a human-sized genome. The check imitates Primer-BLAST
  and has not been compared with the NCBI site itself. Genes with many
  pseudogenes (GAPDH) may have no pair that passes: the app then offers pairs that pass
  a weaker check (4, then 3 mismatches, without the Primer-BLAST sites) and warns. Give
  a transcriptome with `--transcripts`, not `--reference`, which would count the splice
  variants of one gene as unintended products.
- **Not compared with experiments:** melting curves.
- **Approximations:** with only a trace of free Mg²⁺ the Tm is about 1.5 °C below
  the value without Mg²⁺; the Q5 and Phusion presets do not reproduce the NEB
  calculator; the desktop app leaves the probe out of the order CSV.
- **Systems:** the desktop app was started and used to design primers on Windows
  Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also
  contains the Apple Silicon build, not started on such a Mac yet. Saving files
  and printing to PDF have not been tried yet; the masker has not been tried on
  Windows or macOS.

The model assumptions are listed in the
[technical notes](docs/technical.md) (in Italian).
