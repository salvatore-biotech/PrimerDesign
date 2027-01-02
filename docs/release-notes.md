Pairs are now good primers as well as unique ones.

- **Tm as Primer-BLAST shows it.** The Tm limits are judged at 50 mM Na⁺, 1.5 mM Mg²⁺, 0.6 mM dNTP and 50 nM primer. With the qPCR settings the old Tm, computed in the master mix, looked about 3.5 °C higher. *qPCR settings* now ask for 59 to 61 °C, at most 1 °C apart. The Tm in your mix is in the details of each pair.
- **No palindromes or sticky 3' ends.** Self-complementarity is at most 4 (2 at the 3' end), complementarity between the two primers at most 5 (2 at the 3' end), on the scale Primer-BLAST uses.
- **At most 3 G/C in the last 5 bases**, and at least one at the very end.
- These rules also decide the ranking, with GC close to 50 %. The values are in the details of each pair, in the TSV file and in the PDF.
- The genome check is unchanged. Where no pair meets every rule, the app relaxes one step at a time and says what it relaxed.

Download one file under **Assets** and open it:

| System | File | First start |
|---|---|---|
| Windows 10 and 11 | `PrimerDesign-windows-x64.exe` | If "Windows protected your PC" appears: *More info*, then *Run anyway* |
| macOS, Apple Silicon and Intel | `PrimerDesign-macos-universal.zip` | Unzip and open the app once. macOS blocks it: go to *System Settings > Privacy & Security* and choose *Open Anyway* |
| Linux, x86-64 | `PrimerDesign-linux-x86_64.AppImage` | Allow it to run: *Properties > Executable*, or `chmod +x` |

The warnings appear because the app is not signed with a paid Apple or Microsoft certificate. Windows needs WebView2, which is part of Windows 11 and of up-to-date Windows 10. Linux needs a distribution from 2022 or later (glibc 2.35).

These files were started and used to design primers on Windows Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also contains the Apple Silicon build, not started on such a Mac yet. Saving files and printing to PDF have not been tried yet.

What PrimerDesign does, how it compares with Primer3 and its known limits are in the [README](https://github.com/salvatore-biotech/PrimerDesign#readme).
