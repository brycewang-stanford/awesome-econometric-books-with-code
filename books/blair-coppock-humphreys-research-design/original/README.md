# Original code

`book/` is the book's Quarto source from the authors' GitHub organisation, DeclareDesign: the R code is in the chunks of the `.qmd` chapters, and `book/scripts_declarations/` holds each numbered design declaration (Declaration 2.1, ...) as its own R script. `rdss/` is the companion R package: helper functions for the design library and the help pages of the data sets.

The book's code, as published at the sources below. The StatsPAI version of its examples is not written yet; this code is what it will follow. Nothing in this repository imports it.

Sources:

- <https://github.com/DeclareDesign/book>
- <https://github.com/cran/rdss>

Licence: no licence stated for `book/` (all rights reserved by the authors); `rdss/` is MIT (see original/rdss/LICENSE), the licence of the R package rdss.

The files are copied unchanged from the sources above so that they can be read next to the data and, later, the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/blair-coppock-humphreys-research-design
```

163 files as of 2026-12-07.
