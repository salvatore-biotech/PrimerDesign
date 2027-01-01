New primer settings and a one-tick start for qPCR.

- **GC clamp** (default 1), **Max poly-X** (default 4, it was a hidden 5) and **optimal GC %** (default 50) under *Primer constraints*, together with the largest Tm difference within a pair.
- **qPCR settings:** one tick fills in starting values for qPCR. Adapt Mg²⁺, salts and dNTP to your master mix.
- The same settings on the command line (`--gc-clamp`, `--max-poly-x`, `--opt-gc`, `--max-tm-difference`, `--qpcr`). The first three are also in Python and WebAssembly.

With the new defaults the same template can give different primers than version 0.1.0. To get closer to the old behaviour set GC clamp to 0 and Max poly-X to 5.

Download one file under **Assets** and open it:

| System | File | First start |
|---|---|---|
| Windows 10 and 11 | `PrimerDesign-windows-x64.exe` | If "Windows protected your PC" appears: *More info*, then *Run anyway* |
| macOS, Apple Silicon and Intel | `PrimerDesign-macos-universal.zip` | Unzip and open the app once. macOS blocks it: go to *System Settings > Privacy & Security* and choose *Open Anyway* |
| Linux, x86-64 | `PrimerDesign-linux-x86_64.AppImage` | Allow it to run: *Properties > Executable*, or `chmod +x` |

The warnings appear because the app is not signed with a paid Apple or Microsoft certificate. Windows needs WebView2, which is part of Windows 11 and of up-to-date Windows 10. Linux needs a distribution from 2022 or later (glibc 2.35).

These files were started and used to design primers on Windows Server 2025, macOS 15 (Intel) and Ubuntu 24.04 and 26.04. The macOS file also contains the Apple Silicon build, not started on such a Mac yet. Saving files and printing to PDF have not been tried yet.

What PrimerDesign does, how it compares with Primer3 and its known limits are in the [README](https://github.com/salvatore-biotech/PrimerDesign#readme).
