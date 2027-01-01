Every pair proposed on human sequences should now give a single gene in Primer-BLAST.

- A primer is taken to bind with up to 4 mismatches instead of 3 (at most 1 in the last 5 bases at the 3' end). On human MMP9 the old limit let through a first pair that could amplify other places; all 5 pairs now pass.
- The genome search was rewritten to keep the stricter check fast.
- Next to the results you read, for example, *Checked against Human (GRCh38): dropped 14 primers that amplify elsewhere*, or that there was nothing to drop. Getting the same pairs with and without a genome is normal when they are already unique.
- With *Human (GRCh38)* pairs are also checked against the human RefSeq transcripts, counting the sites that Primer-BLAST reports. Primer-BLAST still lists the other splice variants of your own gene unless *Allow splice variants* is ticked. Where no pair passes the full check, the app shows pairs that pass a weaker one and warns that Primer-BLAST may show other products.
- The app downloads the human genome, the human transcripts and *E. coli* from NCBI once (873 MB and 136 MB for human; about 1.7 GB of free disk while it works, 1 GB afterwards). If you already have the genome, only the transcripts are downloaded; until they arrive, runs use the genome alone and say so. Choose a genome, or your own FASTA file, under *Reference genome*.

Download one file under **Assets** and open it:

| System | File | First start |
|---|---|---|
| Windows 10 and 11 | `PrimerDesign-windows-x64.exe` | If "Windows protected your PC" appears: *More info*, then *Run anyway* |
| macOS, Apple Silicon and Intel | `PrimerDesign-macos-universal.zip` | Unzip and open the app once. macOS blocks it: go to *System Settings > Privacy & Security* and choose *Open Anyway* |
| Linux, x86-64 | `PrimerDesign-linux-x86_64.AppImage` | Allow it to run: *Properties > Executable*, or `chmod +x` |

The warnings appear because the app is not signed with a paid Apple or Microsoft certificate. Windows needs WebView2, which is part of Windows 11 and of up-to-date Windows 10. Linux needs a distribution from 2022 or later (glibc 2.35).

These files were started and used to design primers on Windows Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also contains the Apple Silicon build, not started on such a Mac yet. Saving files and printing to PDF have not been tried yet.

What PrimerDesign does, how it compares with Primer3 and its known limits are in the [README](https://github.com/salvatore-biotech/PrimerDesign#readme).
