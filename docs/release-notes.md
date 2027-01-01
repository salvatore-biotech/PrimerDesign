Human and *E. coli* genomes, ready to use.

- **Downloaded once:** at its first start the app downloads both genomes from NCBI (873 MB for human, GRCh38; 1.4 MB for *E. coli* K-12) and keeps them on disk. You can design primers meanwhile, stop the download, or resume it. It needs about 1.7 GB of free disk while it works, 0.8 GB afterwards.
- Under *Reference genome* choose **Human**, **E. coli K-12** or **Other**, to give your own FASTA file. Pairs that could amplify anything else in that genome are dropped.

Download one file under **Assets** and open it:

| System | File | First start |
|---|---|---|
| Windows 10 and 11 | `PrimerDesign-windows-x64.exe` | If "Windows protected your PC" appears: *More info*, then *Run anyway* |
| macOS, Apple Silicon and Intel | `PrimerDesign-macos-universal.zip` | Unzip and open the app once. macOS blocks it: go to *System Settings > Privacy & Security* and choose *Open Anyway* |
| Linux, x86-64 | `PrimerDesign-linux-x86_64.AppImage` | Allow it to run: *Properties > Executable*, or `chmod +x` |

The warnings appear because the app is not signed with a paid Apple or Microsoft certificate. Windows needs WebView2, which is part of Windows 11 and of up-to-date Windows 10. Linux needs a distribution from 2022 or later (glibc 2.35).

These files were started and used to design primers on Windows Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also contains the Apple Silicon build, not started on such a Mac yet. Saving files and printing to PDF have not been tried yet.

What PrimerDesign does, how it compares with Primer3 and its known limits are in the [README](https://github.com/salvatore-biotech/PrimerDesign#readme).
