# Original code

Imbens and Rubin publish no code for the book. These are Kentaro Matsuura's reproductions of its model-based (Bayesian) analyses of chapters 8, 9, 10 and 25: R drivers (`run-model*.R`), the Stan models (`model/*.stan`) and, for chapter 25, his result summary. They cover only the model-based chapters; the book's other examples (Fisher and Neyman inference, propensity-score methods, the Lalonde analyses) have no published code.

The book's code, as published at the sources below. The StatsPAI version of its examples is not written yet; this code is what it will follow. Nothing in this repository imports it.

Sources:

- <https://github.com/MatsuuraKentaro/reproducing_references>

Licence: no licence stated (all rights reserved by the author of the reproductions).

The files are copied unchanged from the sources above so that they can be read next to the data and, later, the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/imbens-rubin-causal-inference
```

16 files as of 2026-12-07.
