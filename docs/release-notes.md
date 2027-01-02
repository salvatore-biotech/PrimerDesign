Primers for qPCR that amplify the cDNA and not genomic DNA.

- **Exon junctions (mRNA).** New group in the app: ask that a primer span an exon-exon junction (the better choice for qPCR), or that a long intron lie between the primers (at least 1000 bp by default). A fast polymerase can cross a short intron, so the second is weaker.
- **Junctions from an accession.** Paste the whole transcript with its FASTA header, or type the accession: RefSeq (`NM_004994.3`) is looked up at NCBI, Ensembl (`ENST…`) at Ensembl. Only the accession is sent. A GFF3 or GenBank file works without the network, and so does a typed list such as `157:801, 390:384`.
- Each pair says which junction its primers span, the amplicon map marks the junctions, and the TSV file and the printed sheet list them.
- With a genome chosen, the junction rule also judges the chromosomes, so that processed pseudogenes are not accepted as your target.
- Command line: `--annotation` and `--junctions span|intron`. Boulder input accepts `SEQUENCE_OVERLAP_JUNCTION_LIST`.

Download one file under **Assets** and open it:

| System | File | First start |
|---|---|---|
| Windows 10 and 11 | `PrimerDesign-windows-x64.exe` | If "Windows protected your PC" appears: *More info*, then *Run anyway* |
| macOS, Apple Silicon and Intel | `PrimerDesign-macos-universal.zip` | Unzip and open the app once. macOS blocks it: go to *System Settings > Privacy & Security* and choose *Open Anyway* |
| Linux, x86-64 | `PrimerDesign-linux-x86_64.AppImage` | Allow it to run: *Properties > Executable*, or `chmod +x` |

The warnings appear because the app is not signed with a paid Apple or Microsoft certificate. Windows needs WebView2, which is part of Windows 11 and of up-to-date Windows 10. Linux needs a distribution from 2022 or later (glibc 2.35).

These files were started and used to design primers on Windows Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also contains the Apple Silicon build, not started on such a Mac yet. Saving files and printing to PDF have not been tried yet.

What PrimerDesign does, how it compares with Primer3 and its known limits are in the [README](https://github.com/salvatore-biotech/PrimerDesign#readme).
