# Original code

The online draft prints its R code in the chapters. `chNN-*.R` hold that code, one file per chapter of <https://bookdown.org/compfinezbook/introFinRbook/>, with a `---- heading` comment before each block. `quarto/` is the Quarto source of the book's next edition (github.com/ezivot/IntroFinRbookQuarto, pinned commit). `IntroCompFinR/` is the author's R package in the version the draft calls (`globalMin.portfolio()`, `tangency.portfolio()`, ...), from the R-Forge mirror.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://bookdown.org/compfinezbook/introFinRbook/Return-Calculations.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Review-of-Random-Variables.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Matrix-Algebra-Review.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Time-Series-Concepts.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Descriptive-Statistics-for-Financial-Data.html>
- <https://bookdown.org/compfinezbook/introFinRbook/The-Gaussian-White-Noise-Model.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Estimation-of-The-GWN-Model.html>
- <https://bookdown.org/compfinezbook/introFinRbook/The-Bootstrap.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Hypothesis-Testing.html>
- <https://bookdown.org/compfinezbook/introFinRbook/GARCH-Model.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Introduction-to-Portfolio-Theory.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Portfolio-Theory-with-Matrix-Algebra.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Portfolio-Theory-No-Shorts.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Risk-Budgeting.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Statistical-Analysis-of-Portfolios.html>
- <https://bookdown.org/compfinezbook/introFinRbook/Single-Index-Model.html>
- <https://github.com/ezivot/IntroFinRbookQuarto>
- <https://github.com/r-forge/introcompfinr>

Licence: no licence stated for the book; IntroCompFinR 1.0 is GPL-2 and the current introcompfinr is MIT (see their DESCRIPTION files).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/zivot-computational-finance
```

51 files as of 2026-12-07.
