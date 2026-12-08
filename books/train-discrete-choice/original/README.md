# Original code

Train publishes Matlab code for two of the book's estimators: mixed logit by maximum simulated likelihood (Chapters 6 and 10, `mxlmsl/`) and by hierarchical Bayes (Chapter 12, `mxlhb/`). Each folder has the author's `ReadMe.txt` and `myrunKT.out`, the output of his own run, kept as the reference results. `mlogit/` holds Train's four exercises for the book (multinomial logit, nested logit, mixed logit, multinomial probit), worked in R by Train and Yves Croissant in the package mlogit 2.0-0: the Quarto sources in `vignettes/` and the R code extracted from them in `inst/doc/`.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://eml.berkeley.edu/Software/source_code/train_mxlmsl_06.zip>
- <https://eml.berkeley.edu/Software/source_code/train_mxlhb_06.zip>
- <https://github.com/cran/mlogit>

Licence: no licence stated (all rights reserved by the authors) for Train's Matlab code; the exercises in `mlogit/` are GPL (>= 2), the licence of the R package mlogit.

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/train-discrete-choice
```

31 files as of 2026-12-07.
