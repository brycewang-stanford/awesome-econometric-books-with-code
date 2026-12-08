# Original code

`stata/` holds the World Bank's do-file for the HISP case, from the book's "Technical Companion" (`Technical-Companion.zip`, September 2016). The World Bank's link to it is dead; the file comes from the Wayback Machine's copy of 7 February 2017. `r/` is the R code of Lukas F. Beiser-McGrath's R walk-through of the same case, taken from his web chapters, one file per chapter.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://web.archive.org/web/20170207162831id_/http://pubdocs.worldbank.org/en/289181475693057414/Technical-Companion.zip>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/intro.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/causal-inference-and-counterfactuals.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/randomised-assignment.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/instrumental-variables.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/regression-discontinuity-designs.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/difference-in-differences.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/matching.html>
- <https://lfbeisermcgrath.github.io/rimpactevaluation/design-and-sampling.html>

Licence: no licence stated (all rights reserved by the authors).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/gertler-impact-evaluation-practice
```

9 files as of 2026-12-07.
