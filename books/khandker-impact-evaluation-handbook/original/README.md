# Original code

The Stata programs of the book's Part 2 exercises (randomization, propensity-score matching, double difference, instrumental variables, regression discontinuity), from the "related materials" of the World Bank Microdata Library's study 436. They read `hh_91`, `hh_98` and `hh_9198` from `..\data\`; see `hie_data.py` one folder up for how to get those files.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://microdata.worldbank.org/index.php/catalog/436/download/13614>
- <https://microdata.worldbank.org/index.php/catalog/436/download/13615>
- <https://microdata.worldbank.org/index.php/catalog/436/download/13616>
- <https://microdata.worldbank.org/index.php/catalog/436/download/13617>
- <https://microdata.worldbank.org/index.php/catalog/436/download/13618>

Licence: no licence stated (World Bank Microdata Library; all rights reserved).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/khandker-impact-evaluation-handbook
```

5 files as of 2026-12-07.
