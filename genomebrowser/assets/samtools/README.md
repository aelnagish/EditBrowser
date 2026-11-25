# Bundled samtools (Windows)

`win64/` is the [Win-NGS samtools 1.23.1 UCRT64 bundle](https://github.com/win-ngs/samtools-windows-bundle)
(`samtools.exe` + runtime DLLs + licenses).

GenomeBrowser uses it only on Windows. macOS and Linux use **pysam** (htslib) instead;
no separate `samtools` install is required there.

Source: https://win-ngs.github.io/
