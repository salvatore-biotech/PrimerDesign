# Third-party notices

## Parameter values in `crates/primerdesign-thermo/src/tables.rs`

The numeric values were published in the scientific literature cited at the top
of that file. The Watson-Crick, mismatch and dangling-end transcriptions were
generated from `seqfold/dna.py` of seqfold 0.7.17 (Lattice Automation, MIT
License, below). They are identical to those in Biopython 1.89, and the
Watson-Crick, internal-mismatch and dangling-end values reproduce the ΔG°37 of
Tables 1-3 of SantaLucia & Hicks (2004) in the test suite.

Loop-length values are from Table 4 of the paper. The special tri- and
tetraloops are transcribed from supplementary Table S1 of the paper
(`scripts/data/santalucia2004_table_s1.txt`), not from seqfold: seqfold 0.7.17
has the sign of ΔS° inverted in 66 tetraloop entries. No Primer3 or GPL code or
data was used.

## Test vectors

`crates/primerdesign-thermo/tests/data/biopython_reference.csv` was produced by
running Biopython (Biopython License) through `scripts/generate_reference.py`.

`crates/primerdesign-dp/tests/data/at_tetraloop_hairpins.tsv` and
`gc_ended_tetraloop_hairpins.tsv` in the same folder: measured hairpin
melting temperatures from Ke et al. 2025, github.com/GreenleafLab/nnn_paper
(MIT License, Copyright (c) 2025 Yuxi; terms as in the licence text below).

`crates/primerdesign-engine/tests/data/bench_validated_pairs.tsv`: primer pairs
and outcomes from the supplementary files of Caldana et al. 2007, Plant Methods
3:7 (CC BY 2.0), Kakar et al. 2008, Plant Methods 4:18 (CC BY 2.0) and Johnston
et al. 2019, Sci Rep 9:209 (CC BY 4.0). Changes: columns reduced, sequences in
upper case, outcome codes spelled out.

## seqfold license

```
MIT License

Copyright (c) 2019 Lattice Automation

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## Dati sperimentali nei test

`crates/primerdesign-thermo/tests/data/owczarzy2008.tsv`: temperature di melting misurate,
trascritte dalle Table 1 e 4 di Owczarzy R. et al. (2008) Biochemistry 47:5336-5353
(PMID 18422348). Usate solo nei test.

## Font nella GUI

IBM Plex Sans e IBM Plex Mono (c) IBM Corp., SIL Open Font License 1.1: `gui/ui/fonts/`.
