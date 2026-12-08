"""Download each book's original code into ``books/<book-slug>/original/``.

    python tools/fetch_original.py                 # every book
    python tools/fetch_original.py books/the-effect

Only code is kept (do-files, R, Python, notebooks, MATLAB, SAS, RATS, the
authors' read-me files); data sets, logs and PDFs are skipped. Each folder
gets a ``README.md`` that names the sources and their licence.

The folders are committed, so the code can be read on GitHub next to the
StatsPAI version. Most of it carries no licence: it is copied unchanged, the
copyright stays with its authors, and each ``README.md`` says so. Run this
script again to pick up the authors' updates.
"""
from __future__ import annotations

import fnmatch
import html
import io
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from urllib.parse import quote

ROOT = Path(__file__).resolve().parent.parent
UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/120 Safari/537.36")

CODE = (".do", ".ado", ".r", ".rmd", ".qmd", ".py", ".ipynb", ".m", ".sas",
        ".rpf", ".prg", ".jl", ".sthlp", ".hlp")
NOTES = ("readme", "read.me", "license", "licence")

MIT_SITE = "https://economics.mit.edu/sites/default/files/"
PUP = "https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/"
WAYBACK = "https://web.archive.org/web/2023id_/"
SW = WAYBACK + "http://www.princeton.edu/~mwatson/Stock-Watson_4E/"
UCLA = ("https://stats.oarc.ucla.edu/stata/examples/eacspd/econometric-analysis-of-"
        "cross-section-and-panel-data-by-jeffrey-m-wooldridgechapter-")
EFFECT_CHAPTERS = [
    "DescribingRelationships", "StatisticalAdjustment", "Matching", "Simulation",
    "FixedEffects", "EventStudies", "DifferenceinDifference", "InstrumentalVariables",
    "RegressionDiscontinuity", "PartialIdentification", "TreatmentEffects",
    "CausalitywithLessModeling", "UndertheRug", "DescribingVariables",
]

NO_LICENCE = "no licence stated (all rights reserved by the authors)"

# slug -> (licence, [sources]). A source is a dict with ``kind`` and:
#   github  repo, ref, include (globs on the path inside the repo), dest
#   zip     url, dest, include (optional globs), flat (drop folders)
#   rar     url, dest
#   file    url, dest (file name)
#   pre     url, dest: every <pre> block of a web page, in order
#   code    url, dest, stem: <pre class="sourceCode LANG"> blocks, one file per language
#   listings url, dest, stem: <code data-lang=LANG> blocks under "Listing n.m" heads
#           (financialriskforecasting.com), one file per language
BOOKS: dict[str, tuple[str, list[dict]]] = {
    "adams-learning-microeconometrics-r": (NO_LICENCE, [
        {"kind": "code", "url": "https://raw.githubusercontent.com/christopherpadams/learningmicrometrics/"
         "68b2a9d78cf23d6dcf527000c66f1e9d28f1b80e/LMMwR.html", "dest": "", "stem": "LMMwR"},
    ]),
    "arel-bundock-model-to-meaning": (NO_LICENCE, [
        {"kind": "zip", "url": "https://github.com/vincentarelbundock/marginaleffects/raw/"
         "9f1e266e1138014c7c5ea2e66e47b2b1e67a9905/website/data/model_to_meaning_r_scripts.zip",
         "dest": "r", "flat": True, "include": [f"scripts/chapters/{c}.R" for c in (
             "who", "challenge", "framework", "hypothesis", "predictions", "comparisons", "slopes",
             "gcomputation", "experiments", "interactions", "categorical", "mrp", "ml",
             "uncertainty")]},
    ] + [
        # only these chapter pages print Python code
        {"kind": "code", "url": f"https://marginaleffects.com/chapters/{c}.html", "dest": "",
         "stem": f"python/{c}"}
        for c in ("who", "framework", "hypothesis", "predictions", "comparisons", "gcomputation",
                  "experiments", "interactions", "python")
    ]),
    "causal-inference-mixtape": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "scunning1975/mixtape", "ref": "master",
         "include": ["Do/*.do", "R/*.R", "python/*.py", "LICENSE", "training_biasadj.do"],
         "dest": ""},
    ]),
    # The Remix prints its R and Stata code in the chapters of the online
    # edition (no code repository): one .R and one .do file per chapter page.
    "causal-inference-remix": (NO_LICENCE, [
        {"kind": "code", "url": f"https://mixtape.scunning.com/{page}.html", "dest": "",
         "stem": page}
        for page in ["03-Potential_Outcomes_and_Randomization", "04-Directed_Acyclical_Graphs",
                     "05-Causal_Cross_Sectional_Designs", "06-Regression_Discontinuity",
                     "07-Instrumental_Variables", "08-Panel_Data", "09-Difference_in_Differences",
                     "10-Complex_Diff_in_Diff", "11-Synthetic_Control"]
    ]),
    "bekes-kezdi-data-analysis":("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "gabors-data-analysis/da_case_studies",
         "ref": "124208bbe522f840b0015ccec1471fc2dbdce420",
         "include": ["ch[0-9][0-9]-*/*.do", "ch[0-9][0-9]-*/*.R", "ch[0-9][0-9]-*/*.py", "ch[0-9][0-9]-*/README*", "ch00-tech-prep/da_helper_functions.*",
                     "LICENSE", "README.md"], "dest": ""},
    ]),
    "barrett-causal-inference-in-r": ("CC BY-NC-SA 4.0 (see original/LICENSE.md)", [
        # the book's Quarto source: the chapters' R code is in the .qmd files
        {"kind": "github", "repo": "r-causal/causal-inference-in-R",
         "ref": "6b1aad5d93bb7f40afb263a8930bde7437b7c17c",
         "include": ["chapters/*.qmd", "appendices/*.qmd", "R/*.R", "LICENSE.md"], "dest": ""},
    ]),
    "baum-modern-econometrics-stata": (NO_LICENCE, [
        {"kind": "file", "url": f"https://www.stata-press.com/data/imeus2/{name}.do",
         "dest": f"{name}.do"}
        for name in [f"ch{n}" for n in range(2, 11)] + ["appendixa", "appendixb", "election2024"]
    ]),
    "becketti-time-series-stata": (NO_LICENCE, [
        {"kind": "file", "url": f"https://www.stata-press.com/data/itsus1r/{name}", "dest": name}
        for name in [f"{s}.do" for s in (
            "juststata-1", "juststata-2", "juststata-3", "juststata-4", "juststata-5",
            "filter-1", "filter-2", "filter-3", "filter-4", "filter-5",
            "forecast-1", "forecast-1a", "forecast-2a", "forecast-2b",
            "ar1-1", "ar1-mdl1", "ar1-mdl2", "ar1-mdl3", "bj-1",
            "gdp-1", "gdp-2", "gdp-3", "gdp-4", "garch-1", "garch-2", "garch-3",
            "var-1", "var-2", "var-3", "var-4", "var-5", "var-6", "var-7", "var-8", "var-9",
            "fig95", "coint-1", "coint-2", "coint-3", "coint-4", "extra")]
        + ["varbench.ado", "varbench.sthlp", "qroots.ado"]
    ]),
    "causalml-book": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "CausalAIBook/MetricsMLNotebooks",
         "ref": "bdf652a8cb18b4c85815330300e848ac8b7534c7",
         "include": ["PM?/python*.ipynb", "CM?/python*.ipynb", "AC?/python*.ipynb", "PM5/*.ipynb",
                     "T/*.ipynb", "T/*.py", "LICENSE", "README*"], "dest": ""},
    ]),
    "causal-inference-what-if": (NO_LICENCE, [
        {"kind": "zip", "url": "https://miguelhernan.org/s/stata_part2.zip", "dest": "stata"},
        {"kind": "zip", "url": "https://miguelhernan.org/s/Rcode_WhatIf_part2.zip", "dest": "r"},
        {"kind": "zip", "url": "https://miguelhernan.org/s/sas_part2.zip", "dest": "sas"},
        {"kind": "github", "repo": "jrfiedler/causal_inference_python_code", "ref": "master",
         "include": ["*.ipynb", "*.py", "README*"], "dest": "python"},
    ]),
    "cameron-trivedi-microeconometrics-mma": (NO_LICENCE, [
        {"kind": "zip", "url": "https://cameron.econ.ucdavis.edu/mmabook/mma10252005.zip",
         "dest": "", "include": ["*.do", "*.sas", "*.lim", "readme.txt"]},
    ] + [
        {"kind": "file", "url": f"https://cameron.econ.ucdavis.edu/mmabook/{name}", "dest": name}
        for name in ["mma26p1melogit.do", "mma27p1milinear.do", "mma27p2milinear.sas",
                     "mma27p3milogit.do", "mma27p4milogit.sas"]
    ]),
    "chen-econometrics-stata": (NO_LICENCE, [
        {"kind": "rar", "dest": "",
         "url": "https://download.s21i.faiusr.com/9251154/0/0/ABUIABBQGAAgr4yjrQYoiJGD_Qc.rar"
                "?f=Data%20%26amp%3B%20Programs-%E6%9C%AC%E7%A7%91%E8%AE%A1%E9%87%8F-2e.rar"
                "&v=1706929483"},
    ]),
    "clarke-applied-microeconometrics": (NO_LICENCE, [
        {"kind": "code", "url": f"https://www.damianclarke.net/books/microeconometrics/{n}{lang}.html",
         "dest": "", "stem": f"ch{n:02d}"}
        for n in range(2, 10) for lang in ("Stata", "Python", "R")
    ]),
    "colonescu-poe-with-r": (NO_LICENCE, [
        {"kind": "code", "url": f"https://bookdown.org/ccolonescu/RPoE4/{page}.html", "dest": "",
         "stem": f"ch{n:02d}_{page}"}
        for n, page in enumerate([
            "intro", "simplelm", "intervalest", "prediction-r-squared-and-modeling",
            "multiplereg", "further-inference-in-multiple-regression", "indvars",
            "heteroskedasticity", "time-series-stationary-variables", "random-regressors",
            "simultaneous-equations-models", "time-series-nonstationarity",
            "vec-and-var-models", "time-varying-volatility-and-arch-models",
            "panel-data-models", "qualitative-and-ldv-models"], start=1)
    ]),
    "croissant-millo-panel-data-r": (
        "no licence stated for `Codes/` (all rights reserved by the authors); `man/` and "
        "`DESCRIPTION` are GPL (>= 2), the licence of the R package pder", [
        # the publisher's companion site: one R file per chapter (Ch1.R ... Ch10.R)
        {"kind": "zip", "dest": "", "include": ["Codes/*.R"],
         "url": "https://epdc.wiley.com/pub/docs/fbc5d1fa-b3c0-4d6f-aaa1-59fa3e2d1d51"},
        # the \examples section of each dataset's help page repeats the book's examples
        {"kind": "github", "repo": "cran/pder", "ref": "1.0-2",
         "include": ["man/*.Rd", "DESCRIPTION"], "dest": ""},
    ]),
    "croissant-microeconometrics-with-r": (NO_LICENCE, [
        # the book's Quarto source: one .qmd per chapter, with the R chunks
        {"kind": "github", "repo": "ycroissant/micsr_book",
         "ref": "7f112cc77b92da005b64bd50e5c51d807ee71aae",
         "include": ["chapters/*.qmd", "_commonR.R", "README.md"], "dest": ""},
    ]),
    "de-chaisemartin-dhaultfoeuille-did": (NO_LICENCE, [
        # The authors' solution do-files, from the SSC package cc_xd_didtextbook
        # (the data sets in the same zip are fetched by dd_data.py, not copied here)
        {"kind": "zip", "dest": "", "url": "http://fmwww.bc.edu/repec/bocode/c/cc_xd_didtextbook.zip",
         "include": ["cc_xd_didtextbook/Solutions/*.do", "cc_xd_didtextbook/Solutions/*/*.do"]},
        # the exercises of Chapters 3-8 solved in Stata, R and Python
        {"kind": "github", "repo": "Credible-Answers/did_book",
         "ref": "4c3b8ec2b045fcc57d12ff3cbf2f6581d764c452",
         "include": ["chapters/ch0[3-8].qmd", "README.md"], "dest": "did_book"},
    ]),
    "ding-first-course-causal-inference": ("CC0 1.0 (licence of the Harvard Dataverse dataset)", [
        # Harvard Dataverse doi:10.7910/DVN/ZX3VEV, version 4.0: file ids never change
        {"kind": "file", "url": f"https://dataverse.harvard.edu/api/access/datafile/{fid}",
         "dest": f"{name}.R"}
        for name, fid in [
            ("chapter01", 7440234), ("chapter02", 7440230), ("chapter03", 7440238),
            ("chapter04", 7440218), ("chapter05", 7440272), ("chapter06", 7445029),
            ("chapter07", 7440239), ("chapter08", 7440260), ("chapter09", 7440271),
            ("chapter11", 7440267), ("chapter12", 7440227), ("chapter13", 7440195),
            ("chapter15", 7440277), ("chapter16", 7440212), ("chapter17", 7440224),
            ("chapter18", 7440214), ("chapter19", 7440221), ("chapter20", 7440259),
            ("chapter21", 7440242), ("chapter22", 7440209), ("chapter23", 7440206),
            ("chapter24", 7440217), ("chapter25", 7440248), ("chapter26", 9661037),
            ("chapter27", 7440278), ("chapter29", 7610311), ("chapterA1", 7440213),
            ("chapterA2", 7440199)]
    ]),
    "dogan-econometrics-with-python": (NO_LICENCE, [
        {"kind": "github", "repo": "osmdogan/Python_Book", "ref": "main",
         "include": ["*.qmd", "README*", "_quarto.yml"], "dest": ""},
    ]),
    "facure-causal-inference-in-python": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "matheusfacure/causal-inference-in-python-code",
         "ref": "db72a50981618cd4f55c7d63863b40a0913e93ec",
         "include": ["causal-inference-in-python/*.ipynb", "Simulated-Data.ipynb", "LICENSE",
                     "README*"], "dest": ""},
    ]),
    "facure-brave-and-true": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "matheusfacure/python-causality-handbook",
         "ref": "4df1445987d3b6f9824d508863a1a2f0a503e888",
         "include": ["causal-inference-for-the-brave-and-true/*.ipynb",
                     "causal-inference-for-the-brave-and-true/*.py", "LICENSE", "README*"], "dest": ""},
    ]),
    "hanck-econometrics-with-r": ("CC BY-NC-SA 4.0 (see original/LICENSE)", [
        {"kind": "github", "repo": "mca91/EconometricsWithR", "ref": "master",
         "include": ["[01][0-9]-ch*.Rmd", "_setup.Rmd", "LICENSE", "README*"], "dest": ""},
    ]),
    "hansen-econometrics": (NO_LICENCE, [
        {"kind": "zip", "dest": "", "flat": True,
         "url": "https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip"},
    ]),
    "hansen-probability-statistics": (NO_LICENCE, [
        {"kind": "zip", "dest": "", "flat": True,
         "url": "https://www.ssc.wisc.edu/~bhansen/probability/ProbabilityRCode.zip"},
    ]),
    "heiss-using-python-intro-econometrics": (NO_LICENCE, [
        {"kind": "zip", "dest": "",
         "url": "http://www.upfie.net/downloads/PySource/UPfIE-secondEd-downloads.zip"},
    ]),
    "heiss-using-r-intro-econometrics": (NO_LICENCE, [
        {"kind": "zip", "dest": "",
         "url": "http://www.upfie.net/downloads/RSource/URfIE-downloads.zip"},
    ]),
    "huber-causal-analysis": (NO_LICENCE, [
        {"kind": "file", "dest": dest, "url": "https://www.unifr.ch/appecon/en/assets/public/uploads/" + quote(src)}
        for src, dest in [("causal analysis - R examples.txt", "causal_analysis_R_examples.R"),
                          ("causal analysis - python examples_16.01.2024.txt", "causal_analysis_python_examples.py"),
                          ("Causal Analysis_slides/Stata Code/stata_code.txt", "causal_analysis_stata_code.do")]
    ]),
    "hyndman-fpp-pythonic": (NO_LICENCE, [
        {"kind": "code", "url": f"https://otexts.com/fpppy/{page}.html", "dest": "",
         "stem": page}
        for page in ["01-intro", "02-graphics", "03-decomposition", "04-features",
                     "05-toolbox", "07-regression", "08-exponential-smoothing", "09-arima",
                     "10-dynamic-regression", "11-hierarchical-forecasting", "12-advanced",
                     "13-practical"]
    ]),
    "islp-statistical-learning": ("BSD-2-Clause (see original/LICENSE)", [
        {"kind": "github", "repo": "intro-stat-learning/ISLP_labs",
         "ref": "e80e1ef2636339226f11badcb962977c24f88ba9",
         "include": ["Ch*-lab.ipynb", "LICENSE", "README*"], "dest": ""},
    ]),
    "kleiber-zeileis-applied-econometrics-with-r":("GPL-2 | GPL-3 (licence of the R package AER)", [
        {"kind": "github", "repo": "cran/AER", "ref": "1.2-17",
         "include": ["demo/*.R", "DESCRIPTION"], "dest": ""},
    ]),
    "long-freese-categorical-dependent-variables": (NO_LICENCE, [
        # The SPost site at indiana.edu is gone; its 2019 snapshot keeps the
        # do-files of the spost13_do package.
        {"kind": "file", "dest": name,
         "url": "http://web.archive.org/web/20191117id_/http://www.indiana.edu:80/"
                f"~jslsoc/stata/spost13_do/{name}"}
        for name in ["rm3ch2-stata.do", "rm3ch3-esttestfit.do", "rm3ch4-interp.do",
                     "rm3ch5-binary-esttestfit.do", "rm3ch6-binary-interp.do",
                     "rm3ch7-ordinal.do", "rm3ch8-nominal.do", "rm3ch9-count.do",
                     "tutorial.do", "spost13_do-master.do"]
    ]),
    "mastering-metrics": (NO_LICENCE, [
        {"kind": "zip", "url": PUP + name + ".zip", "dest": name, "flat": True}
        for name in ["Chapter-1-Table-1-1", "Chapter-1-Tables-1-3-1-4", "Chapter-3-Table-3-3",
                     "Chapter-4-Table-4-1-Fig-4-2-4-4-4-5", "Chapter-5-Fig-5-1-5-2-5-3",
                     "Chapter-5-Tables-5-2-5-3", "Chapter-6-Fig-6-3-6-4", "Chapter-6-Table-6-3",
                     "Chapter-6-Tables-6-4-6-5-Fig-6-1-6-2"]
    ]),
    "microeconometrics-using-stata": (NO_LICENCE, [
        {"kind": "zip", "url": "https://www.stata-press.com/data/mus2/mus2.zip", "dest": "",
         "flat": True},
    ]),
    # Stata Press publishes no do-files for this book: the ivrm2 package holds
    # the data and the showcoding command only.
    "mitchell-interpreting-regression-models": (NO_LICENCE, [
        {"kind": "file", "url": f"https://www.stata-press.com/data/ivrm2/{name}", "dest": name}
        for name in ["ivrm2.pkg", "showcoding.ado", "showcoding.sthlp"]
    ]),
    # The authors' do-files for every chapter of both volumes, from Stata Press.
    "rabe-hesketh-skrondal-multilevel": (NO_LICENCE, [
        {"kind": "file", "url": f"https://www.stata-press.com/data/mlmus4/{name}", "dest": name}
        for name in [f"ch{j}.do" for j in range(1, 17)] + ["part3intro.do", "ch10table.do", "scotmaps.do"]
    ]),
    "mostly-harmless-econometrics": (NO_LICENCE, [
        {"kind": "zip", "url": MIT_SITE + "inline-files/BRL_Moulton.zip", "dest": "BRL_Moulton"},
        {"kind": "file", "url": MIT_SITE + "inline-files/mmoulton_post.do",
         "dest": "mmoulton_post.do"},
        {"kind": "zip", "url": MIT_SITE + "inline-files/Lee2008%20%281%29.zip", "dest": ""},
        {"kind": "zip", "url": MIT_SITE + "inline-files/chapt4.zip", "dest": "chapt4"},
        {"kind": "zip", "url": MIT_SITE + "inline-files/njmin.zip", "dest": "njmin"},
        {"kind": "zip", "dest": "",
         "url": "https://www.dropbox.com/s/m6o0704ohzwep4s/outsourcingatwill_table7.zip?dl=1"},
        # the rest of the archive's code: Tables 3.3.2-3.3.3, Figures 4.6.1-4.6.3,
        # Figure 5.2.3, the table on p. 13, Tables 8.1.1 and 8.2.1
        *({"kind": "file", "url": MIT_SITE + f"inline-files/{name}", "dest": name}
          for name in ["page13.do", "Dehejia-Wahba.do", "mc_2sls.do", "graderep.do",
                       "mc_robust.do", "krueger.do"]),
        # Angrist's data archive: the papers behind Tables 4.1.1-4.6.2, 6.2.1, 7.1.1, 7.2.1
        *({"kind": "file", "url": MIT_SITE + "inline-files/" + quote(f"QOB Table {t}.do"),
           "dest": f"AK1991/QOB Table {t}.do"} for t in ["IV", "V", "VI"]),
        *({"kind": "file", "url": MIT_SITE + f"inline-files/AngristLavy_Table{t}.do",
           "dest": f"AngristLavy1999/AngristLavy_Table{t}.do"} for t in range(2, 6)),
        {"kind": "zip", "url": MIT_SITE + "publications/angchefer06soft.zip", "dest": "ACF2006"},
        *({"kind": "file", "url": MIT_SITE + path, "dest": "AAI2002/" + path.split("/")[1]}
          for path in ["inline-files/qeffectsfinal.m", "inline-files/gregkb.m.txt",
                       "publications/quantlsf.m"]),
    ]),
    "practical-introduction-rd": (NO_LICENCE, [
        {"kind": "github", "repo": "rdpackages-replication/CIT_2020_CUP", "ref": "main",
         "include": ["*.do", "*.R", "*.py", "README*"], "dest": "CIT_2020_CUP"},
        {"kind": "github", "repo": "rdpackages-replication/CIT_2024_CUP", "ref": "main",
         "include": ["*.do", "*.R", "*.py", "README*"], "dest": "CIT_2024_CUP"},
    ]),
    "paccagnini-macroeconometrics": (NO_LICENCE, [
        {"kind": "github", "repo": "AlessiaPaccagnini/Macroeconometrics_book",
         "ref": "955886402cac198e5f3bd49309ba10e48203af38",
         "include": ["*.py", "*.R", "*.m", "*.md", "README*"], "dest": ""},
    ]),
    "principles-of-econometrics": (NO_LICENCE, [
        {"kind": "zip", "url": "https://www.stata.com/texts/s4poe5/s4poe5_dofiles.zip",
         "dest": "", "flat": True},
    ]),
    "stock-watson-introduction-to-econometrics": (NO_LICENCE, [
        {"kind": "zip", "url": f"{SW}stock_watson_4E_replication_chapter{n}.zip",
         "dest": f"ch{n:02d}", "flat": True}
        for n in (2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 15)
    ]),
    "the-effect": (NO_LICENCE, [
        {"kind": "code", "url": f"https://theeffectbook.net/ch-{name}.html", "dest": "",
         "stem": name}
        for name in EFFECT_CHAPTERS
    ]),
    "wooldridge-cross-section-panel": (NO_LICENCE, [
        {"kind": "pre", "url": UCLA + tail + "/", "dest": f"ch{n:02d}.txt"}
        for n, tail in [
            (4, "4-the-single-equation-linear-model-and-ols-estimation"),
            (5, "5-instrumental-variables-estimation-of-single-equation-linear-models"),
            (6, "6-additional-single-equation-topics"),
            (7, "7-estimating-systems-of-equations-by-ols-and-gls"),
            (9, "9-simultaneous-equations-models"),
            (10, "10-basic-linear-unobserved-effects-panel-data-models"),
            (11, "11-more-topics-in-linear-unobserved-effects-models"),
            (15, "15-discrete-response-models"),
            (16, "16-corner-solution-outcomes-and-censored-regression-models"),
            (17, "17-sample-selection-attrition-and-stratified-sampling"),
            (18, "18-estimating-average-treatment-effects"),
            (19, "19-count-data-and-related-models"),
            (20, "20-duration-analysis"),
        ]
    ]),
    "core-doing-economics": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "aeturrell/core_python", "ref": "2cd19898cdfe815cda5d917074a2652b99f1c593",
         "include": ["empirical_project_*.ipynb", "LICENSE", "README.md"], "dest": ""},
    ]),
    "turrell-coding-for-economists": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "aeturrell/coding-for-economists",
         "ref": "713331999edc4add248a634e39f2d1652f253cfb",
         "include": ["econmt-probability-random.ipynb", "econmt-statistics.ipynb",
                     "econmt-regression.ipynb", "econmt-generalised-models.ipynb",
                     "econmt-diagnostics.ipynb", "time-series.ipynb", "time-fcasts-env.ipynb",
                     "ml-sup.ipynb", "LICENSE", "README.md"], "dest": ""},
    ]),
    "imai-quantitative-social-science": ("GPL-2 (see original/LICENSE; DESCRIPTION says GPL-3)", [
        {"kind": "github", "repo": "kosukeimai/qss", "ref": "3d6144d4c6fa29ff1fb0a7edb681490b22340bbb",
         "include": ["*/*.R", "*/*.Rmd", "*/README.md", "README.md", "LICENSE", "DESCRIPTION"], "dest": ""},
    ]),
    "wooldridge-introductory-econometrics": (NO_LICENCE, [
        {"kind": "github", "repo": "danielbr2/U.FIE", "ref": "main",
         "include": ["*.py", "README*"], "dest": "upfie"},
    ]),
    "shumway-stoffer-time-series": (NO_LICENCE, [
        {"kind": "github", "repo": "nickpoison/tsa5", "ref": "c97b3f208a55e6f01eb32af2993e4288a5d3ce0b",
         "include": ["textRcode.md", "README.md"], "dest": ""},
    ]),
    "brooks-econometrics-for-finance": (NO_LICENCE, [
        {"kind": "github", "repo": "alokswaincontact/financial-econometrics-in-python",
         "ref": "65e19c809f4ab2c7040f0d0cab3dbce338581b96",
         "include": ["src/*.py", "README*"], "dest": ""},
    ]),
    "tsay-financial-data-r": (NO_LICENCE, [
        {"kind": "file",
         "url": f"https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/introts/{name}",
         "dest": name}
        for name in [f"ch{n}rscripts.txt" for n in (1, 2, 4, 5, 6, 7)] + [
            "acd.r", "archtest.r", "backtest.r", "backtestgarch.r", "egarch.r", "evtvar.r",
            "ewmavol.r", "foreplot.r", "garchm.r", "geosize.r", "gmvp.r", "hf2ts.r", "hfanal.r",
            "hfchg.r", "hill.r", "igarch.r", "ma.r", "ngarch.r", "ohlc.r", "rmeasure.r",
            "rmeasuresim.r", "rmfit.r", "simgarcht.r", "tgarch11.r", "vold2m.r"]
    ]),
    "rey-geographic-data-science": ("CC BY-NC-ND (see original/LICENSE)", [
        {"kind": "github", "repo": "gdsbook/book",
         "ref": "6449c5e5bf12b7305881d7af3fe0fefbe078df94",
         "include": ["notebooks/*.qmd", "LICENSE", "README*"], "dest": ""},
    ]),
    # The authors' site serves an incomplete certificate chain; the Wayback copies are byte-identical.
    "ruppert-matteson-sdafe": (NO_LICENCE, [
        {"kind": "file",
         "url": "https://web.archive.org/web/20170106064346id_/"
                f"https://people.orie.cornell.edu/davidr/SDAFE2/Rscripts/{name}",
         "dest": name}
        for name in ["SDAFE2.R", "returns.R", "bonds.R", "EDA.R", "univ_dist.R", "bootstrap.R",
                     "multivariate.R", "copulas.R", "regression-basics.R",
                     "regression-troubleshooting.R", "regression-AdvancedTopics.R", "univTS.R",
                     "tsII.R", "garch.R", "cointegration.R", "portfolios.R", "capm.R", "factor.R",
                     "risk.R", "bayes.R", "nonparametric.R"]
    ]),
    "gaillac-lhour-ml-econometrics": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "jeremylhour/ml4econometrics",
         "ref": "f82e49d03675a7a16fd7446e8dc1a2c85b559faf",
         "include": ["ch*/*.ipynb", "ch*/*.R", "ch*/*.sh", "ml4econometrics/*.py", "LICENSE",
                     "README*"], "dest": ""},
    ]),
    # Books with data and original code only: no StatsPAI version yet.
    "baltagi-panel-data": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/baltagi/baltagi_panel_data_stata_code.html', 'dest': 'negash-stata/baltagi_panel_data_stata.txt'},
    ]),
    "bauwens-bayesian-dynamic": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://perso.uclouvain.be/luc.bauwens/Bayes/Ch7CDA.zip', 'dest': 'Ch7CDA', 'include': ['*.prg', '*.PRG', '*.g', '*.G', '*Readme.txt', '*Notice.brp', '*Xbrp.BAT', '*Bmbook.dat', '*.OUT', '*.out'], 'flat': True},
        {'kind': 'zip', 'url': 'https://perso.uclouvain.be/luc.bauwens/Bayes/Ch7ARCH.zip', 'dest': 'Ch7ARCH', 'include': ['*.prg', '*.PRG', '*.g', '*.G', '*Readme.txt', '*Notice.brp', '*Xbrp.BAT', '*Bmbook.dat', '*.OUT', '*.out'], 'flat': True},
        {'kind': 'zip', 'url': 'https://perso.uclouvain.be/luc.bauwens/Bayes/Ch9Money.ZIP', 'dest': 'Ch9Money', 'include': ['*.prg', '*.PRG', '*.g', '*.G', '*Readme.txt', '*Notice.brp', '*Xbrp.BAT', '*Bmbook.dat', '*.OUT', '*.out'], 'flat': True},
        {'kind': 'zip', 'url': 'https://perso.uclouvain.be/luc.bauwens/Bayes/Ch9Imports.ZIP', 'dest': 'Ch9Imports', 'include': ['*.prg', '*.PRG', '*.g', '*.G', '*Readme.txt', '*Notice.brp', '*Xbrp.BAT', '*Bmbook.dat', '*.OUT', '*.out'], 'flat': True},
        {'kind': 'zip', 'url': 'https://perso.uclouvain.be/luc.bauwens/Bayes/AppendixB.zip', 'dest': 'AppendixB', 'include': ['*.prg', '*.PRG', '*.g', '*.G', '*Readme.txt', '*Notice.brp', '*Xbrp.BAT', '*Bmbook.dat', '*.OUT', '*.out'], 'flat': True},
        {'kind': 'zip', 'url': 'https://perso.uclouvain.be/luc.bauwens/Bayes/Ch8.zip', 'dest': 'Ch8', 'include': ['*Readme.txt'], 'flat': True},
    ]),
    "bivand-applied-spatial-data-r": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/hello.R', 'dest': 'hello.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/hello_mod.R', 'dest': 'hello_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/cm.R', 'dest': 'cm.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/cm_mod.R', 'dest': 'cm_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/vis.R', 'dest': 'vis.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/vis_mod.R', 'dest': 'vis_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/die.R', 'dest': 'die.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/die_mod.R', 'dest': 'die_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/cm2.R', 'dest': 'cm2.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/cm2_mod.R', 'dest': 'cm2_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/std.R', 'dest': 'std.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/std_mod.R', 'dest': 'std_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/sppa.R', 'dest': 'sppa.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/sppa_mod.R', 'dest': 'sppa_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/geos.R', 'dest': 'geos.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/geos_mod.R', 'dest': 'geos_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/lat.R', 'dest': 'lat.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/lat_mod.R', 'dest': 'lat_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/dismap.R', 'dest': 'dismap.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/dismap_mod.R', 'dest': 'dismap_mod.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/die_snow.R', 'dest': 'die_snow.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/dismap_INLA.R', 'dest': 'dismap_INLA.R'},
        {'kind': 'file', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/book2ed/dismap_WinBUGS.R', 'dest': 'dismap_WinBUGS.R'},
        {'kind': 'zip', 'url': 'https://raw.githubusercontent.com/r-spatial/asdar-book.org/fcbb3cdcf7191c2075b4c31ef459c700c44b9e5a/docs/bundles2ed/geos_bundle.zip', 'dest': '', 'include': ['m1m2.R']},
    ]),
    "blair-coppock-humphreys-research-design": ('no licence stated for `book/` (all rights reserved by the authors); `rdss/` is MIT (see original/rdss/LICENSE), the licence of the R package rdss', [
        {'kind': 'github', 'repo': 'DeclareDesign/book', 'ref': 'ac4e15f7f558e1e3f29722ddc7ed6e0a92cb67b6', 'include': ['*.qmd', 'scripts/*.R', 'scripts_declarations/*.R', 'DESCRIPTION'], 'dest': 'book'},
        {'kind': 'github', 'repo': 'cran/rdss', 'ref': '1.0.16', 'include': ['R/*.R', 'man/*.Rd', 'DESCRIPTION', 'LICENSE', 'README.md', 'NEWS.md'], 'dest': 'rdss'},
    ]),
    "bogetoft-otto-benchmarking": ('GPL (>= 2), the licence of the R package Benchmarking', [
        {'kind': 'github', 'repo': 'cran/Benchmarking', 'ref': '0.33', 'include': ['man/*.Rd', 'DESCRIPTION'], 'dest': ''},
    ]),
    "cameron-analysis-economics-data": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch01.R', 'dest': 'R/aed_ch01.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch02.R', 'dest': 'R/aed_ch02.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch03.R', 'dest': 'R/aed_ch03.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch04.R', 'dest': 'R/aed_ch04.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch05.R', 'dest': 'R/aed_ch05.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch06.R', 'dest': 'R/aed_ch06.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch07.R', 'dest': 'R/aed_ch07.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch08.R', 'dest': 'R/aed_ch08.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch09.R', 'dest': 'R/aed_ch09.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch10.R', 'dest': 'R/aed_ch10.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch11.R', 'dest': 'R/aed_ch11.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch15.R', 'dest': 'R/aed_ch15.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch16.R', 'dest': 'R/aed_ch16.R'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch01.do', 'dest': 'stata/aed_ch01.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch02.do', 'dest': 'stata/aed_ch02.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch03.do', 'dest': 'stata/aed_ch03.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch04.do', 'dest': 'stata/aed_ch04.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch05.do', 'dest': 'stata/aed_ch05.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch06.do', 'dest': 'stata/aed_ch06.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch07.do', 'dest': 'stata/aed_ch07.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch08.do', 'dest': 'stata/aed_ch08.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch09.do', 'dest': 'stata/aed_ch09.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch10.do', 'dest': 'stata/aed_ch10.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch11.do', 'dest': 'stata/aed_ch11.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch12.do', 'dest': 'stata/aed_ch12.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch14.do', 'dest': 'stata/aed_ch14.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch15.do', 'dest': 'stata/aed_ch15.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch16.do', 'dest': 'stata/aed_ch16.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch17.do', 'dest': 'stata/aed_ch17.do'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch01.inp', 'dest': 'gretl/aed_ch01.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch02.inp', 'dest': 'gretl/aed_ch02.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch03.inp', 'dest': 'gretl/aed_ch03.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch04.inp', 'dest': 'gretl/aed_ch04.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch05.inp', 'dest': 'gretl/aed_ch05.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch06.inp', 'dest': 'gretl/aed_ch06.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch07.inp', 'dest': 'gretl/aed_ch07.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch08.inp', 'dest': 'gretl/aed_ch08.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch09.inp', 'dest': 'gretl/aed_ch09.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch10.inp', 'dest': 'gretl/aed_ch10.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch11.inp', 'dest': 'gretl/aed_ch11.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch14.inp', 'dest': 'gretl/aed_ch14.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch15.inp', 'dest': 'gretl/aed_ch15.inp'},
        {'kind': 'file', 'url': 'https://cameron.econ.ucdavis.edu/aed/aed_ch16.inp', 'dest': 'gretl/aed_ch16.inp'},
        {'kind': 'github', 'repo': 'quarcs-lab/metricsai', 'ref': '85e53fba67a472298b955637661089cad1087132', 'include': ['notebooks_colab/ch[0-9][0-9]_*.ipynb', 'notebooks_colab/README.md'], 'dest': 'metricsai'},
    ]),
    "cameron-trivedi-count-data": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://cameron.econ.ucdavis.edu/racd2/racd2_june072013.zip', 'dest': ''},
    ]),
    "chan-koop-bayesian-methods": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/accept_sampling.m', 'dest': 'ch11/accept_sampling.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/acceptreject.m', 'dest': 'ch11/acceptreject.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q3.m', 'dest': 'ch11/ch11q3.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q3a.m', 'dest': 'ch11/ch11q3a.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q3e.m', 'dest': 'ch11/ch11q3e.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q4.m', 'dest': 'ch11/ch11q4.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q5.m', 'dest': 'ch11/ch11q5.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/gendat.m', 'dest': 'ch11/gendat.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter11/importance_sampling2.m', 'dest': 'ch11/importance_sampling2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q13.m', 'dest': 'ch12/ch11q13.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch11q7.m', 'dest': 'ch12/ch11q7.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch13q2_000.m', 'dest': 'ch12/ch13q2_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch13q2w.m', 'dest': 'ch12/ch13q2w.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch13q3_000.m', 'dest': 'ch12/ch13q3_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch13q4_000.m', 'dest': 'ch12/ch13q4_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/clean_prodfun.m', 'dest': 'ch12/clean_prodfun.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/count_changepoint.m', 'dest': 'ch12/count_changepoint.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/diagnostics.m', 'dest': 'ch12/diagnostics.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter12/fit_lightbulb.m', 'dest': 'ch12/fit_lightbulb.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter12/gibbs_convergence.m', 'dest': 'ch12/gibbs_convergence.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/gibbs_sur_000.m', 'dest': 'ch12/gibbs_sur_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter12/linreg_ma1.m', 'dest': 'ch12/linreg_ma1.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter12/llike_MA1.m', 'dest': 'ch12/llike_MA1.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/manufact_diminish_000.m', 'dest': 'ch12/manufact_diminish_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/manufact_gibbs.m', 'dest': 'ch12/manufact_gibbs.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/num_variance.m', 'dest': 'ch12/num_variance.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/reg_changepoint.m', 'dest': 'ch12/reg_changepoint.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/sim_check.m', 'dest': 'ch12/sim_check.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter12/slice_mixture3.m', 'dest': 'ch12/slice_mixture3.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter12/slice_sampling_3x2.m', 'dest': 'ch12/slice_sampling_3x2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/centered_parm.m', 'dest': 'ch13/centered_parm.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/centered_parm_gibbs.m', 'dest': 'ch13/centered_parm_gibbs.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/gen_nonpdata.m', 'dest': 'ch13/gen_nonpdata.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/nonparm_ex.m', 'dest': 'ch13/nonparm_ex.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/rats_gibbs.m', 'dest': 'ch13/rats_gibbs.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/uncentered_parm.m', 'dest': 'ch13/uncentered_parm.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/uncentered_parm_gibbs.m', 'dest': 'ch13/uncentered_parm_gibbs.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch14q13.m', 'dest': 'ch14/ch14q13.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch14q13dgp.m', 'dest': 'ch14/ch14q13dgp.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/clean_affdata.m', 'dest': 'ch14/clean_affdata.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/clean_healthdata.m', 'dest': 'ch14/clean_healthdata.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/gen_probitdat.m', 'dest': 'ch14/gen_probitdat.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/gen_tobit.m', 'dest': 'ch14/gen_tobit.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/missdata.m', 'dest': 'ch14/missdata.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/mnprobit3.m', 'dest': 'ch14/mnprobit3.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ord_prob.m', 'dest': 'ch14/ord_prob.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ord_prob2.m', 'dest': 'ch14/ord_prob2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ord_treat_gen.m', 'dest': 'ch14/ord_treat_gen.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/readme_health.txt', 'dest': 'ch14/readme_health.txt'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/tobit_gibbs_000.m', 'dest': 'ch14/tobit_gibbs_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/twopart.m', 'dest': 'ch14/twopart.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/twopart_trade.m', 'dest': 'ch14/twopart_trade.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/bimod_mix.m', 'dest': 'ch15/bimod_mix.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/chi3_mix.m', 'dest': 'ch15/chi3_mix.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter15/invgaussrnd.m', 'dest': 'ch15/invgaussrnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/lognorm_mix_000.m', 'dest': 'ch15/lognorm_mix_000.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/plot_skew.m', 'dest': 'ch15/plot_skew.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter15/quantilereg_withscale.m', 'dest': 'ch15/quantilereg_withscale.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/runmix.m', 'dest': 'ch15/runmix.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/schiz.m', 'dest': 'ch15/schiz.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/skew_normal.m', 'dest': 'ch15/skew_normal.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter16/Draw_IG.m', 'dest': 'ch16/Draw_IG.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter16/Draw_Normal.m', 'dest': 'ch16/Draw_Normal.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter16/Draw_iGamma.m', 'dest': 'ch16/Draw_iGamma.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter16/LASSO.m', 'dest': 'ch16/LASSO.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ch16q3.m', 'dest': 'ch16/ch16q3.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/mlcalc.m', 'dest': 'ch16/mlcalc.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/smithkohn.m', 'dest': 'ch16/smithkohn.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/ssvs.m', 'dest': 'ch16/ssvs.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_1/ar_geweke88.m', 'dest': 'ch17/code_for_exercise_1/ar_geweke88.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_1/chis_rnd.m', 'dest': 'ch17/code_for_exercise_1/chis_rnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_1/is_scalar.m', 'dest': 'ch17/code_for_exercise_1/is_scalar.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_1/tdis_rnd.m', 'dest': 'ch17/code_for_exercise_1/tdis_rnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_2/TAR_homo.m', 'dest': 'ch17/code_for_exercise_2/TAR_homo.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_2/TAR_thresh.m', 'dest': 'ch17/code_for_exercise_2/TAR_thresh.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_3/TAR_other_triggers.m', 'dest': 'ch17/code_for_exercise_3/TAR_other_triggers.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_4/TAR_hetero.m', 'dest': 'ch17/code_for_exercise_4/TAR_hetero.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter17/code_for_exercise_5/sims_uhlig.m', 'dest': 'ch17/code_for_exercise_5/sims_uhlig.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_1/UC.m', 'dest': 'ch18/code_for_exercise_1/UC.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_2/UC_output_gap.m', 'dest': 'ch18/code_for_exercise_2/UC_output_gap.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_3/UC_noncen_sim.m', 'dest': 'ch18/code_for_exercise_3/UC_noncen_sim.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_3/sample_beta.m', 'dest': 'ch18/code_for_exercise_3/sample_beta.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_4/DF.m', 'dest': 'ch18/code_for_exercise_4/DF.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_4/SURform2.m', 'dest': 'ch18/code_for_exercise_4/SURform2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_5/Markov_switch.m', 'dest': 'ch18/code_for_exercise_5/Markov_switch.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_5/invgamrnd.m', 'dest': 'ch18/code_for_exercise_5/invgamrnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_5/linreg_MS.m', 'dest': 'ch18/code_for_exercise_5/linreg_MS.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_5/tnormrnd.m', 'dest': 'ch18/code_for_exercise_5/tnormrnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter18/code_for_exercise_5/truncnorm2.m', 'dest': 'ch18/code_for_exercise_5/truncnorm2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_1/SVRW.m', 'dest': 'ch19/code_for_exercise_1/SVRW.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_1/SV_AUD_eg.m', 'dest': 'ch19/code_for_exercise_1/SV_AUD_eg.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_2/SVRW_gam.m', 'dest': 'ch19/code_for_exercise_2/SVRW_gam.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_2/UCSV_gam.m', 'dest': 'ch19/code_for_exercise_2/UCSV_gam.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_3/SVM.m', 'dest': 'ch19/code_for_exercise_3/SVM.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_3/sample_SVM_h.m', 'dest': 'ch19/code_for_exercise_3/sample_SVM_h.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_4/ARCH.m', 'dest': 'ch19/code_for_exercise_4/ARCH.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_5/GARCH.m', 'dest': 'ch19/code_for_exercise_5/GARCH.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter19/code_for_exercise_5/loglike_garch.m', 'dest': 'ch19/code_for_exercise_5/loglike_garch.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_1/SURform2.m', 'dest': 'ch20/code_for_exercise_1/SURform2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_1/VAR.m', 'dest': 'ch20/code_for_exercise_1/VAR.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_1/construct_IR.m', 'dest': 'ch20/code_for_exercise_1/construct_IR.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_2/bvar_minnesota.m', 'dest': 'ch20/code_for_exercise_2/bvar_minnesota.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_5/VAR_SVSS.m', 'dest': 'ch20/code_for_exercise_5/VAR_SVSS.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_5/bernoullirnd.m', 'dest': 'ch20/code_for_exercise_5/bernoullirnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_5/gamm_rnd.m', 'dest': 'ch20/code_for_exercise_5/gamm_rnd.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_5/mlag2.m', 'dest': 'ch20/code_for_exercise_5/mlag2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_5/prior_hyper.m', 'dest': 'ch20/code_for_exercise_5/prior_hyper.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_5/wish.m', 'dest': 'ch20/code_for_exercise_5/wish.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_6/SURform.m', 'dest': 'ch20/code_for_exercise_6/SURform.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_6/SURform2.m', 'dest': 'ch20/code_for_exercise_6/SURform2.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_6/VAR_TVP.m', 'dest': 'ch20/code_for_exercise_6/VAR_TVP.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_7/SVRW.m', 'dest': 'ch20/code_for_exercise_7/SVRW.m'},
        {'kind': 'file', 'url': 'https://web.ics.purdue.edu/~jltobias/second_edition/Chapter20/code_for_exercise_7/VAR_SV.m', 'dest': 'ch20/code_for_exercise_7/VAR_SV.m'},
    ]),
    "cryer-chan-time-series": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://homepage.stat.uiowa.edu/~kchan/TSA/scripts/scripts.zip', 'dest': ''},
    ]),
    "danielsson-financial-risk-forecasting": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB0/', 'dest': '', 'stem': 'appendix'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia0/', 'dest': '', 'stem': 'appendix'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB1/', 'dest': '', 'stem': 'ch01'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia1/', 'dest': '', 'stem': 'ch01'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB2/', 'dest': '', 'stem': 'ch02'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia2/', 'dest': '', 'stem': 'ch02'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB3/', 'dest': '', 'stem': 'ch03'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia3/', 'dest': '', 'stem': 'ch03'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB4/', 'dest': '', 'stem': 'ch04'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia4/', 'dest': '', 'stem': 'ch04'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB5/', 'dest': '', 'stem': 'ch05'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia5/', 'dest': '', 'stem': 'ch05'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB6/', 'dest': '', 'stem': 'ch06'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia6/', 'dest': '', 'stem': 'ch06'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB7/', 'dest': '', 'stem': 'ch07'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia7/', 'dest': '', 'stem': 'ch07'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB8/', 'dest': '', 'stem': 'ch08'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia8/', 'dest': '', 'stem': 'ch08'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/RMATLAB9/', 'dest': '', 'stem': 'ch09'},
        {'kind': 'listings', 'url': 'https://www.financialriskforecasting.com/code/PythonJulia9/', 'dest': '', 'stem': 'ch09'},
    ]),
    "enders-applied-time-series": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://time-series.net/assets/docs/TextExamples.3131104.zip', 'dest': '', 'include': ['TextExamples/*.RPF', 'TextExamples/*.src']},
    ]),
    "gerber-green-field-experiments": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42360', 'dest': 'Angrist_et_al_AER_2006_Code_Box_7_1_Table_7_5.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42277', 'dest': 'Arceneaux_AAAPSSsubset_2005_CodeforCh3.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42325', 'dest': 'Chapter9_RI_for_multiple_comparisons.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42336', 'dest': 'Dupas_WorkingPaper_2010_Code_Figures_11_2_11_3.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42316', 'dest': 'figure_4-3_resresplot.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42378', 'dest': 'Gerber_Green_APSRsubset_2005_CodeforCh5.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42313', 'dest': 'GerberGreebBook_Chapter9_Rosen.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42275', 'dest': 'GerberGreenBook_Chapter10_Exercise_10-3.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42374', 'dest': 'GerberGreenBook_Chapter11_Code_Figure_11_1.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42365', 'dest': 'GerberGreenBook_Chapter2_HowToRandomize_7treat2.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42261', 'dest': 'GerberGreenBook_Chapter2_Simulation_7_treat_2_Table_2_1.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42363', 'dest': 'GerberGreenBook_Chapter3_Figure_1.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42379', 'dest': 'GerberGreenBook_Chapter3_RIandTTest_Box_3_7.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42321', 'dest': 'GerberGreenBook_Chapter4_Code_Figure_4_1_and_4_2.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42358', 'dest': 'GerberGreenBook_Chapter4_Code_Figure_4_3.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42317', 'dest': 'GerberGreenBook_Chapter6_ft19_SensitivityTestForExclusionRestriction.r'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42288', 'dest': 'GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Box_6_6.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42319', 'dest': 'GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Table_6_5.do'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42340', 'dest': 'GerberGreenBook_Chapter7_Table_7_6.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42366', 'dest': 'GerberGreenBook_Chapter7_Table_7_6_Manski_bounds.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42377', 'dest': 'GerberGreenBook_Chapter8_Code_Figures_8_2_8_3_8_4.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42364', 'dest': 'GerberGreenBook_Chapter9_Equation_9_19.do'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42322', 'dest': 'GerberGreenBook_Chapter9_PlotandFtest_Figure_9_1.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42323', 'dest': 'Mullainathan_et_al_BookChapterSubset_2010_RCode_Boxes_6_3_6_4_6_5.R'},
        {'kind': 'file', 'url': 'https://dataverse.yale.edu/api/access/datafile/42355', 'dest': 'Titiunik_WorkingPaper_2010_Code_Boxes_13_1_13_2.R'},
    ]),
    "gertler-impact-evaluation-practice": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://web.archive.org/web/20170207162831id_/http://pubdocs.worldbank.org/en/289181475693057414/Technical-Companion.zip', 'dest': 'stata', 'include': ['*.do'], 'flat': True},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/intro.html', 'dest': '', 'stem': 'r/01_intro'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/causal-inference-and-counterfactuals.html', 'dest': '', 'stem': 'r/02_causal-inference-and-counterfactuals'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/randomised-assignment.html', 'dest': '', 'stem': 'r/03_randomised-assignment'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/instrumental-variables.html', 'dest': '', 'stem': 'r/04_instrumental-variables'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/regression-discontinuity-designs.html', 'dest': '', 'stem': 'r/05_regression-discontinuity-designs'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/difference-in-differences.html', 'dest': '', 'stem': 'r/06_difference-in-differences'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/matching.html', 'dest': '', 'stem': 'r/07_matching'},
        {'kind': 'code', 'url': 'https://lfbeisermcgrath.github.io/rimpactevaluation/design-and-sampling.html', 'dest': '', 'stem': 'r/08_design-and-sampling'},
    ]),
    "gould-ml-stata": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://www.stata-press.com/data/ml5/ml5.zip', 'dest': '', 'flat': True},
    ]),
    "greene-econometric-analysis": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/greene8/grexample1_r.html', 'dest': 'negash-r/chapter01.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/greene8/grexample2_r.html', 'dest': 'negash-r/chapter02.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/greene8/grexample3_r.html', 'dest': 'negash-r/chapter03.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/greene8/grexample5_r.html', 'dest': 'negash-r/chapter05.R'},
    ]),
    "guo-fraser-propensity-score": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter3-text.doc', 'dest': 'stata/PSA-Chapter3-text.doc'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter4-text-Section-4-4-1.docx', 'dest': 'stata/PSA-Chapter4-text-Section-4-4-1.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter4-text-Section-4-4-2.docx', 'dest': 'stata/PSA-Chapter4-text-Section-4-4-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter4-text-Section-4-4-3.docx', 'dest': 'stata/PSA-Chapter4-text-Section-4-4-3.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter5-text-Section-5-8-1.docx', 'dest': 'stata/PSA-Chapter5-text-Section-5-8-1.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter5-text-Sections-5-8-2-to-5-8-4.docx', 'dest': 'stata/PSA-Chapter5-text-Sections-5-8-2-to-5-8-4.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter5-text-Section-5-8-5.docx', 'dest': 'stata/PSA-Chapter5-text-Section-5-8-5.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter5-text-Section-5-8-6.docx', 'dest': 'stata/PSA-Chapter5-text-Section-5-8-6.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter6-text-Section-6-5-2.docx', 'dest': 'stata/PSA-Chapter6-text-Section-6-5-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter6-text-Section-6-5-3.doc', 'dest': 'stata/PSA-Chapter6-text-Section-6-5-3.doc'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter7-Section-7-3-1.docx', 'dest': 'stata/PSA-Chapter7-Section-7-3-1.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter7-Section-7-3-2.docx', 'dest': 'stata/PSA-Chapter7-Section-7-3-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter7-Section-7-3-3.doc', 'dest': 'stata/PSA-Chapter7-Section-7-3-3.doc'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter8-text-Section-8-4-1.docx', 'dest': 'stata/PSA-Chapter8-text-Section-8-4-1.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter8-text-Section-8-4-2.docx', 'dest': 'stata/PSA-Chapter8-text-Section-8-4-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter9-text-Section-9-4-1.docx', 'dest': 'stata/PSA-Chapter9-text-Section-9-4-1.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter9-text-Section-9-4-2.docx', 'dest': 'stata/PSA-Chapter9-text-Section-9-4-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter10-text-Section-10-5.docx', 'dest': 'stata/PSA-Chapter10-text-Section-10-5.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter10-text-Section-10-6-1.docx', 'dest': 'stata/PSA-Chapter10-text-Section-10-6-1.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter10-text-Section-10-6-2.docx', 'dest': 'stata/PSA-Chapter10-text-Section-10-6-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter11-text-Section-11-2.docx', 'dest': 'stata/PSA-Chapter11-text-Section-11-2.docx'},
        {'kind': 'file', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/PSA-Chapter11-text-Section-11-5.docx', 'dest': 'stata/PSA-Chapter11-text-Section-11-5.docx'},
        {'kind': 'zip', 'url': 'https://ssw.unc.edu/wp-content/uploads/sites/509/2021/02/PSA-R_Code_Data.zip', 'dest': 'r', 'include': ['*.Rmd']},
    ]),
    "hamilton-time-series": ("GPL (>= 2), the licence stated in RcompHam94's DESCRIPTION", [
        {'kind': 'zip', 'url': 'https://econweb.ucsd.edu/~jhamilto/RcompHam94_0.1.zip', 'dest': '', 'include': ['RcompHam94/DESCRIPTION', 'RcompHam94/demo/*.R', 'RcompHam94/doc/*.H', 'RcompHam94/doc/Companion.R', 'RcompHam94/doc/Companion.Rnw']},
    ]),
    "hardin-hilbe-glm": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://www.stata-press.com/data/hh4/glme4.zip', 'dest': '', 'include': ['*.do', '*.c']},
    ]),
    "hayashi-econometrics": ('MIT (see original/LICENSE)', [
        {'kind': 'github', 'repo': 'lachlandeer/hayashir', 'ref': '753b146eaea0686b628df77e0fe98b2f98fb7987', 'include': ['vignettes/*.Rmd', 'data-raw/*.R', 'R/*.R', 'README.md', 'LICENSE'], 'dest': ''},
    ]),
    "heiss-using-julia-intro-econometrics": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://urfie.net/downloads/JlSource/UJfIE-downloads.zip', 'dest': '', 'include': ['JlSource/*/*.jl', 'JlSource/*/*.py', 'JlSource/*/*.R', 'JlSource/*/*.ipynb']},
    ]),
    "henderson-parmeter-nonparametric": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1AIgcE3_ke_auOiKNfQ4HmZ2kdqlaRC4I', 'dest': 'sourcecode/chapter2.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1NgYp3wXtmChU3pfNuFQaGuH7czThS-lF', 'dest': 'sourcecode/chapter3.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1QfxMxh4WLF7lLc6RVm1HATeTMumHgeZa', 'dest': 'sourcecode/chapter4.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1r0e1nfCCTT4QxU3aHIQ9gHoixkKcHzRf', 'dest': 'sourcecode/bump.r'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1fhwMhhllZZtv7E0CaU3_C_QCTZQtIFP4', 'dest': 'sourcecode/chapter5.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=10BAWMcufa0-E3MqJUsDnkuRbSSSrzIR6', 'dest': 'sourcecode/chapter6.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=17dY42RBz7TswRCSj78SXewHRSw4pskpW', 'dest': 'sourcecode/chapter7.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1oNoOKv-xn7stltGbY87qcyhfO33Hcm_Z', 'dest': 'sourcecode/chapter8.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1En8hRoxX1TWsCHV71xUss3wl4POfJrce', 'dest': 'sourcecode/chapter9.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1e1yC88Ck82Mn2pguQl720zQrO86HMOQo', 'dest': 'sourcecode/chapter10.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=160fxQyPtHdQvc3QPqGKXDLdWjzTx_bee', 'dest': 'sourcecode/chapter11.code.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=13qrE12l2480GR4gwWhc69MlP2Tw9o9uY', 'dest': 'sourcecode/cons_lib.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1ZD5f5I6vmZyI13hJCXAPJzV1uaNlcKk8', 'dest': 'sourcecode/table.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1XxAPWOP8wa2MHY4GXuY7uKNr-B4OI4us', 'dest': 'chapter1.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1Z1ziCPA68U_gpXrRQ5k7ramsfRqtucto', 'dest': 'chapter2.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=17tDuW6COfQXwjZo3wh77oR8ExNIUWrFm', 'dest': 'chapter3.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=14EkR3XohGnZ4RS8basTDUnVYgZU1i3QO', 'dest': 'chapter4.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1Bf5LG9y7kSpq9Wt1w8gNxaf2BWM1CBj8', 'dest': 'chapter5.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1PLTw_e4_i1Uy_UxBKRgf6kBJrpk2Oq5S', 'dest': 'chapter6.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1dne-cQbdAUtJnLctI6uWDtty8faa8B4i', 'dest': 'chapter7.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1x29IZ2RYzzDmOmeFvtR5fRsrDQ3kklap', 'dest': 'chapter8.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1SgdtunoKyj-jj15tCmuNhpVhAROEg5DF', 'dest': 'chapter9.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1Weue1ZPCv8p6jOARDD-Zmjh5s8dc9QCB', 'dest': 'chapter10.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1vHzt0i9nDDbSkPPddQAPgbD_mzExms11', 'dest': 'chapter11.replicate.R'},
        {'kind': 'file', 'url': 'https://drive.google.com/uc?export=download&id=1PbdoyDRo2rwbXAfxXPWqiCyuqfAmlNBu', 'dest': 'chapter12.replicate.R'},
    ]),
    "imbens-rubin-causal-inference": ('no licence stated (all rights reserved by the author of the reproductions)', [
        {'kind': 'github', 'repo': 'MatsuuraKentaro/reproducing_references', 'ref': '98b8b3bef5cdeba432966a7e3ffe962ec9dd613c', 'include': ['Imbens_and_Rubin_2015/*.R', 'Imbens_and_Rubin_2015/*.stan', 'Imbens_and_Rubin_2015/*/output/result-summary.txt'], 'dest': ''},
    ]),
    "jones-applied-health-economics": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_2.do', 'dest': 'AHE_2ed_Ch_2.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_3%2612.do', 'dest': 'AHE_2ed_Ch_3&12.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_4.do', 'dest': 'AHE_2ed_Ch_4.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/gop%20do%20file.do', 'dest': 'gop do file.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/hopit%20do%20file.do', 'dest': 'hopit do file.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_5.do', 'dest': 'AHE_2ed_Ch_5.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/APE_probit.do', 'dest': 'APE_probit.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/APE_mvprobit.do', 'dest': 'APE_mvprobit.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_6.do', 'dest': 'AHE_2ed_Ch_6.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_7.do', 'dest': 'AHE_2ed_Ch_7.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_8.do', 'dest': 'AHE_2ed_Ch_8.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/hausman_alt.do', 'dest': 'hausman_alt.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_9.do', 'dest': 'AHE_2ed_Ch_9.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_10.do', 'dest': 'AHE_2ed_Ch_10.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/AHE_2ed_Ch_11.do', 'dest': 'AHE_2ed_Ch_11.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/lcnb_pan%20do%20file.do', 'dest': 'lcnb_pan do file.do'},
        {'kind': 'file', 'url': 'https://www.york.ac.uk/media/economics/documents/herc/2012/lchurdle_pan%20do%20file.do', 'dest': 'lchurdle_pan do file.do'},
    ]),
    "khandker-impact-evaluation-handbook": ('no licence stated (World Bank Microdata Library; all rights reserved)', [
        {'kind': 'file', 'url': 'https://microdata.worldbank.org/index.php/catalog/436/download/13614', 'dest': 'dd.do'},
        {'kind': 'file', 'url': 'https://microdata.worldbank.org/index.php/catalog/436/download/13615', 'dest': 'iv.do'},
        {'kind': 'file', 'url': 'https://microdata.worldbank.org/index.php/catalog/436/download/13616', 'dest': 'psm.do'},
        {'kind': 'file', 'url': 'https://microdata.worldbank.org/index.php/catalog/436/download/13617', 'dest': 'random.do'},
        {'kind': 'file', 'url': 'https://microdata.worldbank.org/index.php/catalog/436/download/13618', 'dest': 'rd.do'},
    ]),
    "kohler-kreuter-data-analysis-stata": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://www.stata-press.com/data/daus4/daus4.zip', 'dest': '', 'include': ['*.do', '*.ado', '*.sthlp', '*.py', '*.dct', '*/denscomp.txt', '*/dyndoc1kkh.txt']},
    ]),
    "mcnulty-people-analytics": ("CC BY-NC-SA 4.0, the licence the book's site states for the online version", [
        {'kind': 'github', 'repo': 'keithmcnulty/regression-handbook-2nd-edition', 'ref': '7c01bc8ee8a11d21feec426750714994cb0de71e', 'include': ['*.qmd', '_quarto*.yml', 'requirements.txt'], 'dest': ''},
    ]),
    "molak-causal-discovery-python": ('MIT (see original/LICENSE)', [
        {'kind': 'github', 'repo': 'PacktPublishing/Causal-Inference-and-Discovery-in-Python', 'ref': '69558086033808502c449f1dc72d7af9cae4746f', 'include': ['Chapter_*.ipynb', 'Extras_*.ipynb', 'EXP -- Chapter_09.ipynb', 'errata/*.ipynb', 'models/causal_bert_pytorch/*.py', 'models/causal_bert_pytorch/README.md', 'causal-pymc.yml', 'causal_book_py39_cuda117.yml', 'LICENSE'], 'dest': ''},
    ]),
    "murnane-willett-methods-matter": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter4/', 'dest': 'stata/ch04.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter7/', 'dest': 'stata/ch07.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter8/', 'dest': 'stata/ch08.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter9/', 'dest': 'stata/ch09.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter10/', 'dest': 'stata/ch10.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter11/', 'dest': 'stata/ch11.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/stata/examples/methods-matter/chapter12/', 'dest': 'stata/ch12.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/sas/examples/methods-matter/chapter4/', 'dest': 'sas/ch04.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/sas/examples/methods-matter/chapter7/', 'dest': 'sas/ch07.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/sas/examples/methods-matter/chapter8/', 'dest': 'sas/ch08.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/sas/examples/methods-matter/chapter9/', 'dest': 'sas/ch09.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/sas/examples/methods-matter/chapter10/', 'dest': 'sas/ch10.txt'},
        {'kind': 'pre', 'url': 'https://stats.oarc.ucla.edu/sas/examples/methods-matter/chapter11/', 'dest': 'sas/ch11.txt'},
    ]),
    "pfaff-cointegrated-time-series": ('GPL (>= 2), the licence of the R package urca (see original/inst/Licenses/)', [
        {'kind': 'github', 'repo': 'cran/urca', 'ref': '1.3-4', 'include': ['inst/book-ex/*.R', 'inst/Licenses/*'], 'dest': ''},
    ]),
    "pfaff-financial-risk-modelling": ('GPL (>= 3), the licence of the R package FRAPO', [
        {'kind': 'github', 'repo': 'cran/FRAPO', 'ref': '0.4-2', 'include': ['inst/BookEx/*', 'man/BookEx.Rd', 'DESCRIPTION'], 'dest': ''},
    ]),
    "ramirez-hassan-bayesian-econometrics": ('GPL-3 for the BSTApp repository (see original/BSTApp/LICENSE); the online book and the code printed in it are CC BY-NC-SA 4.0', [
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/negative-binomial-model.html', 'dest': '', 'stem': 'chapters/negative-binomial-model'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec10_4.html', 'dest': '', 'stem': 'chapters/sec10_4'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec11.html', 'dest': '', 'stem': 'chapters/sec11'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec11_1.html', 'dest': '', 'stem': 'chapters/sec11_1'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec11_2.html', 'dest': '', 'stem': 'chapters/sec11_2'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12.html', 'dest': '', 'stem': 'chapters/sec12'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_2.html', 'dest': '', 'stem': 'chapters/sec12_2'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_3.html', 'dest': '', 'stem': 'chapters/sec12_3'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_4.html', 'dest': '', 'stem': 'chapters/sec12_4'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_5.html', 'dest': '', 'stem': 'chapters/sec12_5'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_2.html', 'dest': '', 'stem': 'chapters/sec13_2'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_3.html', 'dest': '', 'stem': 'chapters/sec13_3'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_4.html', 'dest': '', 'stem': 'chapters/sec13_4'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_5.html', 'dest': '', 'stem': 'chapters/sec13_5'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_6.html', 'dest': '', 'stem': 'chapters/sec13_6'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_7.html', 'dest': '', 'stem': 'chapters/sec13_7'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_8.html', 'dest': '', 'stem': 'chapters/sec13_8'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_9.html', 'dest': '', 'stem': 'chapters/sec13_9'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_10.html', 'dest': '', 'stem': 'chapters/sec13_10'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec14.html', 'dest': '', 'stem': 'chapters/sec14'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec14_1.html', 'dest': '', 'stem': 'chapters/sec14_1'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec14_2.html', 'dest': '', 'stem': 'chapters/sec14_2'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec24.html', 'dest': '', 'stem': 'chapters/sec24'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec26.html', 'dest': '', 'stem': 'chapters/sec26'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec42.html', 'dest': '', 'stem': 'chapters/sec42'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec43.html', 'dest': '', 'stem': 'chapters/sec43'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec51.html', 'dest': '', 'stem': 'chapters/sec51'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec52.html', 'dest': '', 'stem': 'chapters/sec52'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec53.html', 'dest': '', 'stem': 'chapters/sec53'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec54.html', 'dest': '', 'stem': 'chapters/sec54'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec61.html', 'dest': '', 'stem': 'chapters/sec61'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec62.html', 'dest': '', 'stem': 'chapters/sec62'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec63.html', 'dest': '', 'stem': 'chapters/sec63'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec65.html', 'dest': '', 'stem': 'chapters/sec65'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec66.html', 'dest': '', 'stem': 'chapters/sec66'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec68.html', 'dest': '', 'stem': 'chapters/sec68'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec69.html', 'dest': '', 'stem': 'chapters/sec69'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec71.html', 'dest': '', 'stem': 'chapters/sec71'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec72.html', 'dest': '', 'stem': 'chapters/sec72'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec73.html', 'dest': '', 'stem': 'chapters/sec73'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec74.html', 'dest': '', 'stem': 'chapters/sec74'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec81.html', 'dest': '', 'stem': 'chapters/sec81'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec82.html', 'dest': '', 'stem': 'chapters/sec82'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec83.html', 'dest': '', 'stem': 'chapters/sec83'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec84.html', 'dest': '', 'stem': 'chapters/sec84'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec91.html', 'dest': '', 'stem': 'chapters/sec91'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec92.html', 'dest': '', 'stem': 'chapters/sec92'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec93.html', 'dest': '', 'stem': 'chapters/sec93'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec102.html', 'dest': '', 'stem': 'chapters/sec102'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec103.html', 'dest': '', 'stem': 'chapters/sec103'},
        {'kind': 'code', 'url': 'https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec610.html', 'dest': '', 'stem': 'chapters/sec610'},
        {'kind': 'github', 'repo': 'BEsmarter-consultancy/BSTApp', 'ref': '349106c1dbb2209372320fe14adfdac7ef3fcb04', 'include': ['*.R', 'README.md', 'LICENSE'], 'dest': 'BSTApp'},
    ]),
    "rosenbaum-design-observational-studies": ('GPL-2 (the licence of the R package DOS2)', [
        {'kind': 'github', 'repo': 'cran/DOS2', 'ref': '0.5.2', 'include': ['R/*.R', 'man/*.Rd', 'DESCRIPTION'], 'dest': ''},
    ]),
    "rosenbaum-observational-studies-theory": ('GPL-2 (the licence of the R packages iTOS, weightedRank and tightenBlock)', [
        {'kind': 'github', 'repo': 'cran/iTOS', 'ref': '1.0.3', 'include': ['R/*.R', 'man/*.Rd', 'DESCRIPTION'], 'dest': 'iTOS'},
        {'kind': 'github', 'repo': 'cran/weightedRank', 'ref': '0.7.2', 'include': ['R/*.R', 'man/*.Rd', 'DESCRIPTION'], 'dest': 'weightedRank'},
        {'kind': 'github', 'repo': 'cran/tightenBlock', 'ref': '0.1.8', 'include': ['R/*.R', 'man/*.Rd', 'DESCRIPTION'], 'dest': 'tightenBlock'},
    ]),
    "rossi-allenby-bayesian-marketing": ('GPL (>= 2) (the licence of the R package bayesm)', [
        {'kind': 'github', 'repo': 'cran/bayesm', 'ref': '3.1-7', 'include': ['man/*.Rd', 'vignettes/*.Rmd', 'DESCRIPTION', 'NEWS.md'], 'dest': ''},
    ]),
    "shumway-stoffer-time-series-data-analysis": ('GPL-3 (see original/LICENSE)', [
        {'kind': 'github', 'repo': 'nickpoison/tsda2', 'ref': '908f8c2aa138e7f2fbbf3730ca49e80ddb1e9a4a', 'include': ['Rcode.md', 'LICENSE'], 'dest': ''},
    ]),
    "taddy-business-data-science": (NO_LICENCE, [
        {'kind': 'github', 'repo': 'TaddyLab/BDS', 'ref': '1191b354a7b6e5dafd16de863eeb84267d693b9e', 'include': ['examples/*.R', 'notebooks/tidy-examples/*/*.Rmd', 'notebooks/tidy-examples/*/*.R', 'notebooks/tidy-examples/README.md', 'README.md'], 'dest': ''},
    ]),
    "thompson-bayesian-stata": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'zip', 'url': 'https://www.stata-press.com/data/bas/bas.zip', 'dest': ''},
    ]),
    "tlverse-targeted-learning": ('CC BY 4.0 (see original/LICENSE.md)', [
        {'kind': 'github', 'repo': 'tlverse/tlverse-handbook', 'ref': '29316935ae82a7c4a8516bf662a67ab605c369e4', 'include': ['[0-9][0-9]-*.Rmd', 'index.Rmd', 'R_code/*.R', '_common.R', '_bookdown.yml', 'DESCRIPTION', 'LICENSE.md'], 'dest': ''},
    ]),
    "train-discrete-choice": ("no licence stated (all rights reserved by the authors) for Train's Matlab code; the exercises in `mlogit/` are GPL (>= 2), the licence of the R package mlogit", [
        {'kind': 'zip', 'url': 'https://eml.berkeley.edu/Software/source_code/train_mxlmsl_06.zip', 'dest': 'mxlmsl', 'include': ['*.m', 'ReadMe.txt', 'myrunKT.out']},
        {'kind': 'zip', 'url': 'https://eml.berkeley.edu/Software/source_code/train_mxlhb_06.zip', 'dest': 'mxlhb', 'include': ['*.m', 'ReadMe.txt', 'myrunKT.out']},
        {'kind': 'github', 'repo': 'cran/mlogit', 'ref': '2.0-0', 'include': ['vignettes/e[1-4].*.qmd', 'inst/doc/e[1-4].*.R'], 'dest': 'mlogit'},
    ]),
    "tsay-analysis-financial-time-series": ('no licence stated (all rights reserved by the author)', [
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/star.r', 'dest': 'star.r'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/nnet-ibm.sor', 'dest': 'nnet-ibm.sor'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/eacd.rats', 'dest': 'eacd.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/wacd.rats', 'dest': 'wacd.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/gacd.rats', 'dest': 'gacd.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/tar-wacd.rats', 'dest': 'tar-wacd.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/hfntra.r', 'dest': 'hfntra.r'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/hfrtn.r', 'dest': 'hfrtn.r'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/kou.f', 'dest': 'kou.f'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/example7-3a.rats', 'dest': 'example7-3a.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/example7-3b.rats', 'dest': 'example7-3b.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/sca-ex-ch8.txt', 'dest': 'sca-ex-ch8.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/qstat.f', 'dest': 'qstat.f'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/sca-ex8-6.txt', 'dest': 'sca-ex8-6.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/hkja-c.rats', 'dest': 'hkja-c.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/hkja-c1.rats', 'dest': 'hkja-c1.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/ibmsp-ex102.rats', 'dest': 'ibmsp-ex102.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/ibmsp-ex102q.rats', 'dest': 'ibmsp-ex102q.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/ibmsp-choles.rats', 'dest': 'ibmsp-choles.rats'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/cholesky-ex103.rats', 'dest': 'cholesky-ex103.rats'},
    ]),
    "tsay-chen-nonlinear-time-series": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch1.txt', 'dest': 'rcommands_ch1.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch2.txt', 'dest': 'rcommands_ch2.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch3.txt', 'dest': 'rcommands_ch3.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch4.txt', 'dest': 'rcommands_ch4.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch5.txt', 'dest': 'rcommands_ch5.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch6.txt', 'dest': 'rcommands_ch6.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch7.txt', 'dest': 'rcommands_ch7.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/rcommands_ch8.txt', 'dest': 'rcommands_ch8.txt'},
    ]),
    "gelman-hill-vehtari-ros": (NO_LICENCE, [
        {"kind": "github", "repo": "avehtari/ROS-Examples",
         "ref": "d35682d03d508e19ab60131e5c123643aac32bc9",
         "include": ["*/*.R", "*/*.Rmd", "*/*.stan", "README.md", "examples.Rmd"], "dest": ""},
    ]),
    "tsay-multivariate-time-series": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch1.txt', 'dest': 'rcommands_ch1.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch2.txt', 'dest': 'rcommands_ch2.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch3.txt', 'dest': 'rcommands_ch3.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch4.txt', 'dest': 'rcommands_ch4.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch5.txt', 'dest': 'rcommands_ch5.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch6.txt', 'dest': 'rcommands_ch6.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/rcommands_ch7.txt', 'dest': 'rcommands_ch7.txt'},
        {'kind': 'file', 'url': 'https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/mbcluster.r', 'dest': 'mbcluster.r'},
    ]),
    "verbeek-modern-econometrics": ('no licence stated (all rights reserved by the authors)', [
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample2.html', 'dest': 'negash-r/chapter02.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample3.html', 'dest': 'negash-r/chapter03.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample4.html', 'dest': 'negash-r/chapter04.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample5.html', 'dest': 'negash-r/chapter05.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample6.html', 'dest': 'negash-r/chapter06.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample7.html', 'dest': 'negash-r/chapter07.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample8.html', 'dest': 'negash-r/chapter08.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample9.html', 'dest': 'negash-r/chapter09.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample10.html', 'dest': 'negash-r/chapter10.R'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample2_s.html', 'dest': 'negash-stata/chapter02.txt'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample3_s.html', 'dest': 'negash-stata/chapter03.txt'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample4_s.html', 'dest': 'negash-stata/chapter04.txt'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample5_s.html', 'dest': 'negash-stata/chapter05.txt'},
        {'kind': 'pre', 'url': 'https://solomonegash.com/econometrics/verbeek5/v5iexample10_s.html', 'dest': 'negash-stata/chapter10.txt'},
    ]),
    "wodtke-zhou-causal-mediation": ('no licence stated for the replication files and the cmed Stata module; the cmedR R package is MIT (see original/cmedR/LICENSE)', [
        {'kind': 'github', 'repo': 'causalMedAnalysis/repFiles', 'ref': '5bbdcc0987d33e315a2b1b4e03e2d547bea80002', 'include': ['code/*.R', 'code/*.do', 'README.md'], 'dest': ''},
        {'kind': 'github', 'repo': 'causalMedAnalysis/cmed', 'ref': '7d6c4ce4df4aa31b2c62d27570e798e14ff8b69a', 'include': ['*.ado', '*.sthlp', '*.pkg', 'README.md'], 'dest': 'cmed'},
        {'kind': 'github', 'repo': 'causalMedAnalysis/cmedR', 'ref': '44d7a9c5523f049986958aaed8362fce77ffe983', 'include': ['R/*.R', 'DESCRIPTION', 'NAMESPACE', 'LICENSE', 'LICENSE.md', 'README.md'], 'dest': 'cmedR'},
    ]),
    "sheppard-python-econometrics": ('NCSA for the code (the text of the notes is CC BY-NC-ND 4.0), as stated on kevinsheppard.com', [
        {'kind': 'zip', 'url': 'https://www.kevinsheppard.com/files/teaching/python/notes/code_from_notes.zip', 'dest': 'code_from_notes', 'include': ['*.py'], 'flat': True},
        {'kind': 'file', 'url': 'https://www.kevinsheppard.com/files/teaching/python/notes/example-gjr-garch.ipynb', 'dest': 'examples/example-gjr-garch.ipynb'},
        {'kind': 'file', 'url': 'https://www.kevinsheppard.com/files/teaching/python/notes/example-fama-macbeth.ipynb', 'dest': 'examples/example-fama-macbeth.ipynb'},
        {'kind': 'file', 'url': 'https://www.kevinsheppard.com/files/teaching/python/notes/example-gmm.ipynb', 'dest': 'examples/example-gmm.ipynb'},
        {'kind': 'file', 'url': 'https://www.kevinsheppard.com/files/teaching/python/notes/example-latex.ipynb', 'dest': 'examples/example-latex.ipynb'},
    ]),
    "zivot-computational-finance": ('no licence stated for the book; IntroCompFinR 1.0 is GPL-2 and the current introcompfinr is MIT (see their DESCRIPTION files)', [
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Return-Calculations.html', 'dest': '', 'stem': 'ch01-Return-Calculations'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Review-of-Random-Variables.html', 'dest': '', 'stem': 'ch02-Review-of-Random-Variables'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Matrix-Algebra-Review.html', 'dest': '', 'stem': 'ch03-Matrix-Algebra-Review'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Time-Series-Concepts.html', 'dest': '', 'stem': 'ch04-Time-Series-Concepts'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Descriptive-Statistics-for-Financial-Data.html', 'dest': '', 'stem': 'ch05-Descriptive-Statistics-for-Financial-Data'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/The-Gaussian-White-Noise-Model.html', 'dest': '', 'stem': 'ch06-The-Gaussian-White-Noise-Model'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Estimation-of-The-GWN-Model.html', 'dest': '', 'stem': 'ch07-Estimation-of-The-GWN-Model'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/The-Bootstrap.html', 'dest': '', 'stem': 'ch08-The-Bootstrap'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Hypothesis-Testing.html', 'dest': '', 'stem': 'ch09-Hypothesis-Testing'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/GARCH-Model.html', 'dest': '', 'stem': 'ch10-GARCH-Model'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Introduction-to-Portfolio-Theory.html', 'dest': '', 'stem': 'ch11-Introduction-to-Portfolio-Theory'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Portfolio-Theory-with-Matrix-Algebra.html', 'dest': '', 'stem': 'ch12-Portfolio-Theory-with-Matrix-Algebra'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Portfolio-Theory-No-Shorts.html', 'dest': '', 'stem': 'ch13-Portfolio-Theory-No-Shorts'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Risk-Budgeting.html', 'dest': '', 'stem': 'ch14-Risk-Budgeting'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Statistical-Analysis-of-Portfolios.html', 'dest': '', 'stem': 'ch15-Statistical-Analysis-of-Portfolios'},
        {'kind': 'code', 'url': 'https://bookdown.org/compfinezbook/introFinRbook/Single-Index-Model.html', 'dest': '', 'stem': 'ch16-Single-Index-Model'},
        {'kind': 'github', 'repo': 'ezivot/IntroFinRbookQuarto', 'ref': '1bf685a0166de0b8991e51bbed4d8548f28998ab', 'include': ['*.qmd', 'README.md'], 'dest': 'quarto'},
        {'kind': 'github', 'repo': 'r-forge/introcompfinr', 'ref': '09ede86b047820965ddce6ef61b326417609adc8', 'include': ['pkg/IntroCompFinR/R/*.R', 'pkg/IntroCompFinR/DESCRIPTION'], 'dest': 'IntroCompFinR'},
    ]),
    "quantecon-lectures": ('CC BY-SA 4.0 (Creative Commons Attribution-ShareAlike 4.0 International), the licence of the QuantEcon lectures', [
        {'kind': 'file', 'url': f'https://raw.githubusercontent.com/QuantEcon/lecture-python-intro/7646400fc9f224e223aca03ff49ad5749d21497d/lectures/{f}.md', 'dest': f'lecture-python-intro/{f}.md'}
        for f in ('simple_linear_regression', 'mle_intro')
    ] + [
        {'kind': 'file', 'url': f'https://raw.githubusercontent.com/QuantEcon/lecture-python.myst/a837f3434b1b0ca6ac8e1934f08579a4d350f1f8/lectures/{f}.md', 'dest': f'lecture-python.myst/{f}.md'}
        for f in ('ols', 'mle', 'hansen_singleton_1982', 'kalman')
    ]),
}

NOTE = {
    "arel-bundock-model-to-meaning":
        "`r/` is the book's R code, one script per chapter, from the archive the author "
        "publishes on <https://marginaleffects.com> (`model_to_meaning_r_scripts.zip` in the "
        "`vincentarelbundock/marginaleffects` repository, commit `9f1e266`). The book's "
        "Quarto sources are not public; `python/` is the Python code printed in each "
        "chapter of the online edition (one file per chapter page, blocks in page order).",
    "wooldridge-introductory-econometrics":
        "The textbook has no official code. These are the Python scripts of Heiss and "
        "Brunner, *Using Python for Introductory Econometrics*, which works through the "
        "same examples. The U.FIE copy has no Python for Chapters 7, 8, 15 and 16; the "
        "same scripts are in "
        "[`heiss-using-python-intro-econometrics/original/`](../../heiss-using-python-intro-econometrics/original/).",
    "wooldridge-cross-section-panel":
        "The textbook has no official code. These are UCLA OARC's Stata textbook examples "
        "(first-edition numbering), saved as the commands and output shown on each page.",
    "the-effect":
        "The book's code is printed in the chapters, not published as files. Each file "
        "here is the code blocks of one chapter in one language, in page order.",
    "dogan-econometrics-with-python":
        "The book is written in Quarto: the Python code is in the chapter sources.",
    "mostly-harmless-econometrics":
        "The MHE Data Archive publishes data for most tables and code for a few: the files "
        "at the top level and in `BRL_Moulton/`, `chapt4/`, `Lee2008/`, `njmin/` and "
        "`table7/`. `AK1991/`, `AngristLavy1999/`, `ACF2006/` and `AAI2002/` are the "
        "programs of the papers behind Tables 4.1.1-4.6.2, 6.2.1, 7.1.1 and 7.2.1, from "
        "Angrist's data archive, which asks for attribution when they are used for "
        "teaching or research.",
    "mitchell-interpreting-regression-models":
        "Stata Press publishes the book's data sets and its `showcoding` command, not "
        "do-files: the commands are printed in the book. The chapter scripts follow "
        "those commands.",
    "croissant-millo-panel-data-r":
        "`Codes/` is the R code of every example, from the book's page on Wiley's "
        "companion site; each file runs on its own with the data of the R package pder.",
    "de-chaisemartin-dhaultfoeuille-did":
        "`cc_xd_didtextbook/` holds the authors' solution do-files from the SSC package "
        "of the same name. `did_book/` is a Quarto book from the authors' GitHub "
        "organisation, Credible-Answers, by Anzony Quispe Rojas and others, that solves "
        "the exercises of Chapters 3-8 in Stata, R and Python.",
    "brooks-econometrics-for-finance":
        "The code of Tao and Brooks, *Python Guide to Introductory Econometrics for "
        "Finance* (2019), from a public GitHub copy: the publisher's companion site needs "
        "a login.",
    "baltagi-panel-data": (
        "Baltagi publishes the data, not code. This is Solomon Negash's Stata companion to the 6th edition: one Stata log (the commands and their output) covering tables of Chapters 2-5 and 7-11. It reads the six book data sets from the Excel files of Springer's zip, and other data (Nickell et al.'s OECD panel, Brueckner's aid and growth data, the public capital productivity file, Vella and Verbeek's union panel) from local copies it does not publish."),
    "bauwens-bayesian-dynamic": (
        "Bauwens publishes the programs and data of some of the book's examples, one zip file per example. The programs are in GAUSS (`.prg`, `.g`); `Ch9Money/Bmbook.dat` is a command file for BRP, the authors' old Fortran Bayesian regression program (the executable `Brp.exe` in the zip is not copied). Each folder keeps the authors' `Readme.txt` and the `.OUT` files that hold the programs' printed results, which the read-me files cite as the book's numbers. The data files themselves are downloaded by `bld_data.py`."),
    "bivand-applied-spatial-data-r": (
        'The R scripts of the second edition\'s ten chapters, from the book\'s site (served from the GitHub repository r-spatial/asdar-book.org): `<chapter>.R` is the verbatim (unchanged) book script and `<chapter>_mod.R` the authors\' "updated and simplified" one. Chapters: `hello` 1, `cm` 2, `vis` 3, `die` 4, `cm2` 5, `std` 6, `sppa` 7, `geos` 8, `lat` 9, `dismap` 10.'),
    "blair-coppock-humphreys-research-design": (
        "`book/` is the book's Quarto source from the authors' GitHub organisation, DeclareDesign: the R code is in the chunks of the `.qmd` chapters, and `book/scripts_declarations/` holds each numbered design declaration (Declaration 2.1, ...) as its own R script. `rdss/` is the companion R package: helper functions for the design library and the help pages of the data sets."),
    "bogetoft-otto-benchmarking": (
        "The book has no separate code files: its R code uses the authors' CRAN package Benchmarking, whose help pages (`man/*.Rd`, the `\\examples` sections) hold the worked examples of each function (`dea`, `sfa`, `dea.boot`, `malmq`, `stoned`, ...) and data set. The files come from the GitHub mirror of CRAN at release 0.33."),
    "cameron-analysis-economics-data": (
        "`R/`, `stata/` and `gretl/` are the author's programs for the chapters, from https://cameron.econ.ucdavis.edu/aed/aedprograms.html. `metricsai/` holds the Python notebooks of Carlos Mendez's metricsAI project (https://quarcs-lab.github.io/metricsai/), which the book's site links to as its Python companion; they follow the book chapter by chapter."),
    "cameron-trivedi-count-data": (
        "Stata was used for most of the book; the R programs are short versions that read the data and fit Poisson models, except Chapter 3 (Poisson and negative binomial) and Chapter 11 (nonparametric and semiparametric methods), which are detailed. The authors' output files (`*.txt`, `*.Rout`) are in the same zip file and not copied here."),
    "chan-koop-bayesian-methods": (
        "The authors' Matlab programs for the computational exercises of Chapters 11-20, as linked from the chapter pages of the book's site (https://web.ics.purdue.edu/~jltobias/bayesmethods.html). Each chapter folder holds the programs its page links, including the shared helper functions (random number generators, densities) the page lists; `code_for_exercise_k/` folders follow the site's layout. `ch14/readme_health.txt` describes the health data set. The data files are downloaded by `bem_data.py`."),
    "cryer-chan-time-series": (
        "The authors' R scripts, one per chapter (chap1.R ... chap15.R), from Chan's page for the book. Their functions and data are in the authors' CRAN package TSA (<https://cran.r-project.org/package=TSA>), not copied here."),
    "danielsson-financial-risk-forecasting": (
        "The book's code is published as web pages of listing pairs at <https://www.financialriskforecasting.com/book-code/>, one page per chapter and pair of languages. Each file here holds one chapter in one language (R and MATLAB as in the book; Python and Julia added later by the author's team), with a `---- Listing n.m` comment before each listing. `appendix.*` is the introduction of Appendix B/C."),
    "enders-applied-time-series": (
        "Enders's RATS programs for the examples of the 4th edition, named by the page of the book they reproduce (`AETS4p088.RPF` = p. 88), with the RATS procedures they call (`*.src`). They read the Excel files that `aets_data.py` downloads, from paths on the author's disk (`c:\\aets4\\...`)."),
    "gerber-green-field-experiments": (
        'The R scripts (and two do-files) that Gerber and Green deposited with the book\'s data on Yale\'s ISPS Dataverse (doi:10.60600/YU/VUH8KD, version 4.0). The Dataverse lists "Custom Dataset Terms" as its terms of use.'),
    "gertler-impact-evaluation-practice": (
        '`stata/` holds the World Bank\'s do-file for the HISP case, from the book\'s "Technical Companion" (`Technical-Companion.zip`, September 2016). The World Bank\'s link to it is dead; the file comes from the Wayback Machine\'s copy of 7 February 2017. `r/` is the R code of Lukas F. Beiser-McGrath\'s R walk-through of the same case, taken from his web chapters, one file per chapter.'),
    "greene-econometric-analysis": (
        "Greene publishes the data, not code (the book's own computations use NLOGIT). These are Solomon Negash's R replications of the examples of Chapters 1, 2, 3 and 5, the only chapters his site serves: each file is the R code of one web page, with the printed output kept as `##` comment lines."),
    "guo-fraser-propensity-score": (
        'The authors publish the Stata syntax of each section as a Word document (`stata/`, kept in that format: `.doc`/`.docx`), not as do-files. `r/` holds the R Markdown versions of the examples written by Shanshan Du, Peter Sun and Shenyang Guo, from the site\'s "R code and data" archive (the archive\'s copies of the data are not kept here; `psa_data.py` downloads the chapters\' Stata data).'),
    "hamilton-time-series": (
        "Hamilton's own example code is in RATS, on Estima's site (<https://estima.com/cgi-bin/bookbrowser_singlebook.cgi?Textbook=hamilton>), not copied here. This folder holds the R companion RcompHam94 by Robert Bell and Matthieu Stigler (2010), which Hamilton links: `demo/pN.R` reproduces the example on page N of the book, and `doc/pN.H` is the Sweave text that explains it. The authors call it incomplete."),
    "hayashi-econometrics": (
        "Hayashi publishes the data of the empirical exercises, not code. This is Lachlan Deer's R package hayashir: `vignettes/chapter-0N.Rmd` work through the empirical exercises of Chapters 1-4 and 6 (its pages for Chapters 5, 7 and 8 say they have no empirical section), `data-raw/*.R` turn Hayashi's text files into the package's data sets, and `R/*.R` document those data sets."),
    "heiss-using-julia-intro-econometrics": (
        "The authors' Julia scripts from the book's site (https://urfie.net/code.html), one folder per chapter (`JlSource/01` ... `JlSource/19`); the same code is on GitHub in danielbr2/U.FIE, `Julia/`. `JlSource/01/Adv-Performance-Py.py` and `-R.R` are the Python and R versions of the speed comparison in Chapter 1; `JlSource/19/jupyter-example.ipynb` is Chapter 19's notebook example."),
    "henderson-parmeter-nonparametric": (
        'The authors\' R code from their replication page (https://www.the-smooth-operators.com/replication), served as Google Drive files. `chapterN.replicate.R` reproduce each chapter\'s examples; they `source()` the estimators in `sourcecode/` (the page\'s "Source Code": `chapterN.code.R`, `bump.r` for the modality tests of Chapter 4, `cons_lib.R` for Chapter 12 and `table.R`) and read the data from a local `data/` folder. The page says: "Feel free to use this code for your own work if you provide an appropriate citation to the book."'),
    "huber-causal-analysis": (
        "The author's code from the book's page at the University of Fribourg (https://www.unifr.ch/appecon/en/research/text-book-causal-analysis.html), published there as text files and saved here unchanged under code extensions: `causal_analysis_R_examples.R` (the book's 52 R examples, numbered as in the book and grouped by chapter), `causal_analysis_python_examples.py` (the same examples in Python, version of 16 January 2024) and `causal_analysis_stata_code.do` (the examples in Stata, where the author wrote them; it reads the CSV files of the page's `data.zip`). The MIT Press page of the book has an earlier PDF of the R examples (Causal_Analysis_R_examples.pdf, 53 examples with one repeated); the text files are the author's later version and are used instead. The data come from the R packages the examples load (see `hca_data.py`)."),
    "imbens-rubin-causal-inference": (
        "Imbens and Rubin publish no code for the book. These are Kentaro Matsuura's reproductions of its model-based (Bayesian) analyses of chapters 8, 9, 10 and 25: R drivers (`run-model*.R`), the Stan models (`model/*.stan`) and, for chapter 25, his result summary. They cover only the model-based chapters; the book's other examples (Fisher and Neyman inference, propensity-score methods, the Lalonde analyses) have no published code."),
    "jones-applied-health-economics": (
        'The Stata do-files of the second edition (2012), Chapters 2-12, from the HEDG software page of the University of York. The `* do file.do` files are helper programs that the chapter do-files call.'),
    "khandker-impact-evaluation-handbook": (
        'The Stata programs of the book\'s Part 2 exercises (randomization, propensity-score matching, double difference, instrumental variables, regression discontinuity), from the "related materials" of the World Bank Microdata Library\'s study 436. They read `hh_91`, `hh_98` and `hh_9198` from `..\\data\\`; see `hie_data.py` one folder up for how to get those files.'),
    "kohler-kreuter-data-analysis-stata": (
        'The do-files, the ado-file `p2`, the `denscomp` program, the dyndoc example and the Python web-scraping example of the book, from the Stata Press zip file. `kkhsoep/error.do` belongs to the GSOEP extract.'),
    "mcnulty-people-analytics": (
        "The second edition's Quarto source from the author's GitHub repository: one `.qmd` per chapter, with the R code and the Python code of the examples in its chunks; `_quarto-html.yml` gives the chapter order, and `requirements.txt` the Python packages. The repository has no licence file; the book's site (`index.qmd`) licenses the online version under CC BY-NC-SA 4.0."),
    "molak-causal-discovery-python": (
        "The publisher's notebooks, one per chapter (Chapters 12 and 15 have none; Chapter 11 has two), saved with their outputs, plus the extra notebooks (`Extras_01__DGPs.ipynb` makes some of the data), the errata notebooks, the CausalBert model code used in Chapter 11, and the conda environment files."),
    "murnane-willett-methods-matter": (
        "The book has no code files of its own. These are UCLA OARC's textbook examples, written with the authors' help: each page shows the Stata or SAS commands for a chapter's examples together with their output, saved here as text, one file per chapter (`stata/`, `sas/`; UCLA has no SAS page for chapter 12)."),
    "pfaff-cointegrated-time-series": (
        "The author ships the R code of the book's listings in his R package urca, as `inst/book-ex/Rcode-<chapter>-<listing>.R` (the package vars carries identical copies). Taken from the GitHub mirror of CRAN at urca release 1.3-4."),
    "pfaff-financial-risk-modelling": (
        "Pfaff ships the book's R listings in his CRAN package FRAPO: `inst/BookEx/C<chapter>R<listing>.R` (Chapters 2-14: 70 R listings and one Stan model). `man/BookEx.Rd` documents them. The files come from the GitHub mirror of CRAN at release 0.4-2."),
    "ramirez-hassan-bayesian-econometrics": (
        "The book prints its R code in the chapters of the online edition. `chapters/` holds that code, one file per web page of the book, named after the page (`sec61.R` is section 6.1, `sec13_4.R` section 13.4, `sec610.R` section 6.10). `BSTApp/` is the author's BEsmarter GUI (a Shiny app) that the chapters also use, with the scripts in `BSTApp/DataSim/` that simulate its template data sets."),
    "rosenbaum-design-observational-studies": (
        'The book\'s code is the author\'s R package DOS2, "Design of Observational Studies, Companion to the Second Edition": `R/` holds its functions and `man/` its help pages, whose `\\examples` sections run the book\'s examples on the package\'s data.'),
    "rosenbaum-observational-studies-theory": (
        'The book\'s code is in the author\'s R package iTOS, "Methods and Examples from Introduction to the Theory of Observational Studies"; the book also uses his packages weightedRank and tightenBlock. Each folder holds one package\'s R functions (`R/`) and help pages (`man/`): the `\\examples` sections of the help pages run the book\'s analyses.'),
    "rossi-allenby-bayesian-marketing": (
        "The book's code is the authors' R package bayesm. `man/` holds its help pages: the `\\examples` section of each one runs the model it documents, and the pages of the data sets (`margarine.Rd`, `Scotch.Rd`, `orangeJuice.Rd`, ...) describe the data and the book's analyses of them. `vignettes/` holds the package's two vignettes. This is bayesm 3.1-7 (2025), the current release, which also serves the book's second edition (2024); the first edition's examples run with it."),
    "shumway-stoffer-time-series-data-analysis": (
        'The authors publish the R code of every example of the 2nd edition as one Markdown file, `Rcode.md`, chapter by chapter. The functions and data it uses are those of their R package astsa (<https://github.com/nickpoison/astsa>).'),
    "taddy-business-data-science": (
        "`examples/` holds the author's R scripts for the book's examples (repository TaddyLab/BDS, pinned commit; the data files of the same folder are downloaded by `bds_data.py`). The scripts are not numbered by chapter; the book README maps them to chapters. `notebooks/tidy-examples/` holds three of the examples rewritten in the tidyverse by contributors. The repository's `notebooks/jupyter-examples/` (one R notebook per chapter, saved with its outputs, 2-8 MB each) is not copied: it runs the same code as `examples/`."),
    "tlverse-targeted-learning": (
        "The handbook's R Markdown source, one `.Rmd` per chapter, and `R_code/`, the R code of each chapter extracted from it (`purl`). `11-tmle3survival.Rmd` is a draft chapter that `_bookdown.yml` leaves out of the online book."),
    "train-discrete-choice": (
        "Train publishes Matlab code for two of the book's estimators: mixed logit by maximum simulated likelihood (Chapters 6 and 10, `mxlmsl/`) and by hierarchical Bayes (Chapter 12, `mxlhb/`). Each folder has the author's `ReadMe.txt` and `myrunKT.out`, the output of his own run, kept as the reference results. `mlogit/` holds Train's four exercises for the book (multinomial logit, nested logit, mixed logit, multinomial probit), worked in R by Train and Yves Croissant in the package mlogit 2.0-0: the Quarto sources in `vignettes/` and the R code extracted from them in `inst/doc/`."),
    "tsay-chen-nonlinear-time-series": (
        "The authors post the R commands of each chapter as a text file. The book's functions are in the CRAN package NTS (<https://cran.r-project.org/package=NTS>), not copied here."),
    "gelman-hill-vehtari-ros": (
        "The authors' R code and notebooks for the book's examples (repository avehtari/ROS-Examples, pinned commit): one folder per example, as listed by chapter in `examples.Rmd`. The models are fitted with rstanarm's `stan_glm`; the data, also in that repository, are downloaded by `ros_data.py`."),
    "tsay-multivariate-time-series": (
        "Tsay posts the R commands of each chapter as a text file (an R session with its output) and one helper script, mbcluster.r. The book's functions are in his CRAN package MTS (<https://cran.r-project.org/package=MTS>), not copied here."),
    "verbeek-modern-econometrics": (
        "Verbeek publishes no code. These are Solomon Negash's replications of the 5th edition's examples: `negash-r/` has the R code of Chapters 2-10 (one file per web page, printed output kept as `##` comment lines), and `negash-stata/` has the Stata logs (commands with their output) of Chapters 2, 3, 4, 5 and 10. Both read the 5th-edition data from a local `Data/` folder."),
    "wodtke-zhou-causal-mediation": (
        "`code/` holds the authors' replication programs, an R and a Stata version of each table and figure (repository causalMedAnalysis/repFiles). The programs need the authors' own estimation commands, which are kept as well: `cmed/` is the Stata module, `cmedR/` the R package (its source in `R/`)."),
    "sheppard-python-econometrics": (
        "`code_from_notes/` is the author's archive of the code in the notes, one file per chapter (`statsmodels_basic.py` is Chapter 21, `examples_basic.py` Chapter 31, `pandas_basic.py` Chapter 16, `probability_and_statistics_functions_basic.py` Chapter 19, `optimization_basic.py` Chapter 22), from code_from_notes.zip on the notes' page (https://www.kevinsheppard.com/teaching/python/notes/). `examples/` holds the notebooks of Chapter 31's worked examples (GJR-GARCH, Fama-MacBeth, GMM, LaTeX output) from the same page. The data files of the archive are downloaded by `pye_data.py`."),
    "zivot-computational-finance": (
        "The online draft prints its R code in the chapters. `chNN-*.R` hold that code, one file per chapter of <https://bookdown.org/compfinezbook/introFinRbook/>, with a `---- heading` comment before each block. `quarto/` is the Quarto source of the book's next edition (github.com/ezivot/IntroFinRbookQuarto, pinned commit). `IntroCompFinR/` is the author's R package in the version the draft calls (`globalMin.portfolio()`, `tangency.portfolio()`, ...), from the R-Forge mirror."),
}


def download(url: str, tries: int = 4) -> bytes:
    # Dropbox answers a browser with a web page and anything else with the file
    # (otexts.com drops the connection when the agent looks like a full browser)
    agent = "Mozilla/5.0" if "dropbox.com" in url or "otexts.com" in url else UA
    request = urllib.request.Request(url, headers={"User-Agent": agent})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=900) as r:
                return r.read()
        except OSError as exc:
            # a server that omits its intermediate certificate: Python's own
            # bundle cannot build the chain, the system's store (curl) can
            if "CERTIFICATE_VERIFY_FAILED" in str(exc) and shutil.which("curl"):
                run = subprocess.run(["curl", "-sfL", "-A", agent, "--max-time", "900", url],
                                     capture_output=True)
                if run.returncode == 0:
                    return run.stdout
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def wanted(path: str, include: list[str] | None) -> bool:
    name = Path(path).name
    if name.startswith((".", ",")) or "__MACOSX" in path or "/.git" in path:
        return False
    if include is not None:
        return any(fnmatch.fnmatch(path, pat) for pat in include)
    low = name.lower()
    return (low.endswith(CODE) or low.startswith(NOTES)
            or ("readme" in low and low.endswith((".txt", ".md", ".rtf"))))


def write(dest: Path, rel: str, data: bytes, flat: bool = False) -> None:
    out = dest / (Path(rel).name if flat else rel)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data)


def unzip(data: bytes, dest: Path, include: list[str] | None, flat: bool) -> None:
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        for member in z.namelist():
            if member.endswith("/") or "__MACOSX" in member:
                continue
            if member.lower().endswith(".zip"):
                unzip(z.read(member), dest, include, flat)
            elif wanted(member, include):
                write(dest, member, z.read(member), flat)


def fetch_github(src: dict, dest: Path) -> None:
    # one API call for the file list, then one raw download per file: some of
    # these repositories are hundreds of megabytes of data and slides
    repo, ref = src["repo"], src["ref"]
    tree = json.loads(download(
        f"https://api.github.com/repos/{repo}/git/trees/{ref}?recursive=1"))
    paths = [e["path"] for e in tree["tree"]
             if e["type"] == "blob" and wanted(e["path"], src["include"])]
    raw = f"https://raw.githubusercontent.com/{repo}/{ref}/"
    with ThreadPoolExecutor(8) as pool:
        for rel, data in zip(paths, pool.map(lambda p: download(raw + quote(p)), paths)):
            write(dest, rel, data)


def fetch_rar(src: dict, dest: Path) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        archive, out = Path(tmp) / "a.rar", Path(tmp) / "x"
        archive.write_bytes(download(src["url"]))
        out.mkdir()
        for cmd in (["bsdtar", "-xf", str(archive), "-C", str(out)],
                    ["7z", "x", "-y", f"-o{out}", str(archive)],
                    ["7zz", "x", "-y", f"-o{out}", str(archive)],
                    ["unar", "-f", "-o", str(out), str(archive)]):
            if shutil.which(cmd[0]) and subprocess.run(cmd, capture_output=True).returncode == 0:
                break
        else:
            raise RuntimeError("cannot unpack the RAR archive: install bsdtar, 7z or unar")
        for f in out.rglob("*"):
            if f.is_file() and wanted(f.name, None):
                write(dest, f.name, f.read_bytes())


def strip_tags(block: str) -> str:
    return html.unescape(re.sub(r"<[^>]+>", "", block))


def fetch_pre(src: dict, dest: Path) -> None:
    page = download(src["url"]).decode("utf-8", errors="replace")
    blocks = [strip_tags(b).strip("\n") for b in re.findall(r"<pre[^>]*>(.*?)</pre>", page, re.S)]
    write(dest, src["dest"], ("\n\n".join(blocks) + "\n").encode())


def fetch_code(src: dict, dest: Path) -> None:
    page = download(src["url"]).decode("utf-8", errors="replace")
    ext = {"r": ".R", "stata": ".do", "python": ".py"}
    comment = {"r": "#", "stata": "*", "python": "#"}
    out: dict[str, list[str]] = {}
    pattern = r'<(h[1-4])[^>]*>(.*?)</\1>|<pre\s+class="sourceCode (\w+)[^"]*"[^>]*>(.*?)</pre>'
    heading = ""
    for m in re.finditer(pattern, page, re.S):
        if m.group(1):
            heading = " ".join(strip_tags(m.group(2)).split())
        elif m.group(3) in ext:
            lang = m.group(3)
            out.setdefault(lang, []).append(
                f"{comment[lang]} ---- {heading}\n{strip_tags(m.group(4)).strip()}\n")
    for lang, blocks in out.items():
        write(dest, src["stem"] + ext[lang], "\n".join(blocks).encode())


def fetch_listings(src: dict, dest: Path) -> None:
    page = download(src["url"]).decode("utf-8", errors="replace")
    ext = {"r": ".R", "matlab": ".m", "python": ".py", "julia": ".jl"}
    comment = {"r": "#", "matlab": "%", "python": "#", "julia": "#"}
    out: dict[str, list[str]] = {}
    pattern = (r'<span class=listing-num>(.*?)</span><span class=listing-title>(.*?)</span>'
               r'|<code data-lang=(\w+)>(.*?)</code>')
    heading = ""
    for m in re.finditer(pattern, page, re.S):
        if m.group(1) is not None:
            heading = " ".join(strip_tags(m.group(1) + ": " + m.group(2)).split())
        elif m.group(3) in ext:
            lang = m.group(3)
            out.setdefault(lang, []).append(
                f"{comment[lang]} ---- {heading}\n{strip_tags(m.group(4)).strip()}\n")
    for lang, blocks in out.items():
        write(dest, src["stem"] + ext[lang], "\n".join(blocks).encode())


def fetch(src: dict, dest: Path) -> None:
    kind = src["kind"]
    if kind == "github":
        fetch_github(src, dest)
    elif kind == "zip":
        unzip(download(src["url"]), dest, src.get("include"), src.get("flat", False))
    elif kind == "rar":
        fetch_rar(src, dest)
    elif kind == "file":
        write(dest, src["dest"], download(src["url"]))
    elif kind == "pre":
        fetch_pre(src, dest)
    elif kind == "code":
        fetch_code(src, dest)
    elif kind == "listings":
        fetch_listings(src, dest)
    else:
        raise ValueError(kind)


def source_url(src: dict) -> str:
    if src["kind"] == "github":
        return f"https://github.com/{src['repo']}"
    return src["url"].replace(WAYBACK, "")


def readme(slug: str, licence: str, sources: list[dict], original: Path) -> str:
    files = sorted(p for p in original.rglob("*") if p.is_file() and p.name != "README.md")
    urls = list(dict.fromkeys(source_url(s) for s in sources))
    lines = ["# Original code", ""]
    if slug in NOTE:
        lines += [NOTE[slug], ""]
    ported = any((ROOT / "books" / slug).glob("ch[0-9]*.py"))
    if ported:
        lines += ["The code this book's StatsPAI version was written against, as published at "
                  "the sources below. It is here to be read side by side with the chapter "
                  "scripts one folder up; nothing in this repository imports it.", "",
                  "Sources:", ""]
    else:
        lines += ["The book's code, as published at the sources below. The StatsPAI version "
                  "of its examples is not written yet; this code is what it will follow. "
                  "Nothing in this repository imports it.", "",
                  "Sources:", ""]
    lines += [f"- <{u}>" for u in urls]
    lines += ["", f"Licence: {licence}.", ""]
    if licence.startswith("no licence stated"):
        lines += ["The files are copied unchanged from the sources above so that they can be "
                  f"read next to {'the StatsPAI version' if ported else 'the data and, later, the StatsPAI version'}. "
                  "The copyright stays with their authors; "
                  "this repository's licence does not cover them. If you hold the rights to "
                  "any of them and want it removed, please open an issue.", "",
                  "To refresh them from the sources:", "",
                  "```bash", f"python tools/fetch_original.py books/{slug}", "```"]
    else:
        lines += ["The files are copied unchanged from the sources above, under that licence."]
    lines += ["", f"{len(files)} files as of {date.today().isoformat()}.", ""]
    return "\n".join(lines)


def build(slug: str) -> int:
    licence, sources = BOOKS[slug]
    original = ROOT / "books" / slug / "original"
    with tempfile.TemporaryDirectory() as tmp:
        stage = Path(tmp) / "original"
        stage.mkdir()
        for src in sources:
            dest = stage / src["dest"] if src["kind"] in ("github", "zip", "rar") else stage
            fetch(src, dest)
        n = sum(p.is_file() for p in stage.rglob("*"))
        if n == 0:
            raise RuntimeError(f"{slug}: nothing downloaded")
        # keep a source's own top-level read-me: ours takes its name
        if (stage / "README.md").exists():
            (stage / "README.md").rename(stage / "README.source.md")
        (stage / "README.md").write_text(readme(slug, licence, sources, stage), encoding="utf-8")
        if original.exists():
            shutil.rmtree(original)
        shutil.copytree(stage, original)
    return n


def main(argv: list[str]) -> int:
    slugs = [Path(a).name for a in argv] or list(BOOKS)
    failed = []
    for slug in slugs:
        if slug not in BOOKS:
            print(f"{slug}: unknown book")
            failed.append(slug)
            continue
        try:
            print(f"{slug}: {build(slug)} files")
        except Exception as exc:  # report and go on to the next book
            print(f"{slug}: FAILED ({type(exc).__name__}: {exc})")
            failed.append(slug)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
