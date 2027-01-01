"""Writes tests/data/biopython_reference.csv: an independent implementation
(Biopython, Biopython License) of SantaLucia & Hicks 2004 and Owczarzy 2004/2008.

    pip install biopython==1.89
    python scripts/generate_reference.py
"""
import pathlib
import random

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt

OUT = pathlib.Path(__file__).resolve().parent.parent / "crates/primerdesign-thermo/tests/data/biopython_reference.csv"
rng = random.Random(20261231)
seqs = ["".join(rng.choice("ACGT") for _ in range(n)) for n in (2, 6, 12, 18, 20, 25, 30, 35, 36, 37, 38, 60)]
seqs += ["GCGCGCGC", "ATATATATAT", "CGCGAATTCGCG", "AAAAAAAAAAAAAAAAAAAA", "GGGGGGGGGGCCCCCCCCCC"]
# (Na, K, Mg, dNTP) in mM; dNTP > 0 is handled here as linear chelation.
salts = [(1000, 0, 0, 0), (50, 0, 0, 0), (0, 50, 0, 0), (10, 40, 0, 0), (0, 50, 1.5, 0.8),
         (0, 50, 0.8, 0.8), (50, 0, 0.1, 0), (50, 0, 0.5, 0), (50, 0, 3, 0), (10, 0, 10, 0),
         (0, 0, 1.5, 0), (0, 0, 10, 0.8), (1, 0, 20, 0), (200, 0, 1.5, 0.2),
         # around the regime thresholds R = 0.22 and R = 6
         (0, 50, 0.1, 0), (0, 50, 0.118, 0), (0, 50, 0.124, 0), (0, 50, 0.3, 0),
         (0, 10, 0.5, 0), (0, 10, 2, 0), (0, 10, 3.5, 0), (0, 10, 3.7, 0), (0, 10, 6, 0)]
rows = ["sequence,na_mm,k_mm,mg_mm,dntp_mm,dna_nm,tm_c"]
for s in seqs:
    selfcomp = str(Seq(s).reverse_complement()) == s
    for na, k, mg, dntp in salts:
        total = 250.0
        conc = dict(dnac1=total, dnac2=0) if selfcomp else dict(dnac1=total / 2, dnac2=total / 2)
        tm = mt.Tm_NN(s, check=False, nn_table=mt.DNA_NN4, selfcomp=selfcomp,
                      Na=na, K=k, Mg=max(mg - dntp, 0), dNTPs=0, saltcorr=7, **conc)
        rows.append(f"{s},{na},{k},{mg},{dntp},{total},{tm:.6f}")
OUT.write_text("\n".join(rows) + "\n")
print(len(rows) - 1, "vectors")
