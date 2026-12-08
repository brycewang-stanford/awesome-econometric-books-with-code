# Original code

`code/` holds the authors' replication programs, an R and a Stata version of each table and figure (repository causalMedAnalysis/repFiles). The programs need the authors' own estimation commands, which are kept as well: `cmed/` is the Stata module, `cmedR/` the R package (its source in `R/`).

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://github.com/causalMedAnalysis/repFiles>
- <https://github.com/causalMedAnalysis/cmed>
- <https://github.com/causalMedAnalysis/cmedR>

Licence: no licence stated for the replication files and the cmed Stata module; the cmedR R package is MIT (see original/cmedR/LICENSE).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/wodtke-zhou-causal-mediation
```

146 files as of 2026-12-07.
