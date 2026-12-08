# Original code

The author's code from the book's page at the University of Fribourg (https://www.unifr.ch/appecon/en/research/text-book-causal-analysis.html), published there as text files and saved here unchanged under code extensions: `causal_analysis_R_examples.R` (the book's 52 R examples, numbered as in the book and grouped by chapter), `causal_analysis_python_examples.py` (the same examples in Python, version of 16 January 2024) and `causal_analysis_stata_code.do` (the examples in Stata, where the author wrote them; it reads the CSV files of the page's `data.zip`). The MIT Press page of the book has an earlier PDF of the R examples (Causal_Analysis_R_examples.pdf, 53 examples with one repeated); the text files are the author's later version and are used instead. The data come from the R packages the examples load (see `hca_data.py`).

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://www.unifr.ch/appecon/en/assets/public/uploads/causal%20analysis%20-%20R%20examples.txt>
- <https://www.unifr.ch/appecon/en/assets/public/uploads/causal%20analysis%20-%20python%20examples_16.01.2024.txt>
- <https://www.unifr.ch/appecon/en/assets/public/uploads/Causal%20Analysis_slides/Stata%20Code/stata_code.txt>

Licence: no licence stated (all rights reserved by the authors).

The files are copied unchanged from the sources above so that they can be read next to the StatsPAI version. The copyright stays with their authors; this repository's licence does not cover them. If you hold the rights to any of them and want it removed, please open an issue.

To refresh them from the sources:

```bash
python tools/fetch_original.py books/huber-causal-analysis
```

3 files as of 2026-12-08.
