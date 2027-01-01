Primers that are unique in the genome, and a new icon.

- **Reference genome:** choose a FASTA file (`.fa` or `.fa.gz`) and pairs that could amplify anything else in it are dropped, after the criterion of Primer-BLAST ([Ye et al. 2012](https://doi.org/10.1186/1471-2105-13-134)). Every position on both strands is compared, without an index. The whole human genome takes about 15 s the first time and 1.1 GB of memory (4 cores); later designs skip the loading.
- On the command line: `--reference genome.fa.gz`, with `--max-mismatches` and `--max-off-target-size`.
- The app has the PrimerDesign logo as its icon.

Download one file under **Assets** and open it:

| System | File | First start |
|---|---|---|
| Windows 10 and 11 | `PrimerDesign-windows-x64.exe` | If "Windows protected your PC" appears: *More info*, then *Run anyway* |
| macOS, Apple Silicon and Intel | `PrimerDesign-macos-universal.zip` | Unzip and open the app once. macOS blocks it: go to *System Settings > Privacy & Security* and choose *Open Anyway* |
| Linux, x86-64 | `PrimerDesign-linux-x86_64.AppImage` | Allow it to run: *Properties > Executable*, or `chmod +x` |

The warnings appear because the app is not signed with a paid Apple or Microsoft certificate. Windows needs WebView2, which is part of Windows 11 and of up-to-date Windows 10. Linux needs a distribution from 2022 or later (glibc 2.35).

These files were started and used to design primers on Windows Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also contains the Apple Silicon build, not started on such a Mac yet. Saving files and printing to PDF have not been tried yet.

What PrimerDesign does, how it compares with Primer3 and its known limits are in the [README](https://github.com/salvatore-biotech/PrimerDesign#readme).
