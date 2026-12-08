# Original code

`examples/` holds the author's R scripts for the book's examples (repository TaddyLab/BDS, pinned commit; the data files of the same folder are downloaded by `bds_data.py`). The scripts are not numbered by chapter; the book README maps them to chapters. `notebooks/tidy-examples/` holds three of the examples rewritten in the tidyverse by contributors. The repository's `notebooks/jupyter-examples/` (one R notebook per chapter, saved with its outputs, 2-8 MB each) is not copied: it runs the same code as `examples/`.

The book's code, as published at the sources below. The StatsPAI version of its examples is not written yet; this code is what it will follow. Nothing in this repository imports it.

Sources:

- <https://github.com/TaddyLab/BDS>

Licence: no licence stated (all rights reserved by the authors).

The files are copied unchanged from the sources above so that they can be read next to the data and, later, the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/taddy-business-data-science
```

42 files as of 2026-12-08.
