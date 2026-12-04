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
BOOKS: dict[str, tuple[str, list[dict]]] = {
    "adams-learning-microeconometrics-r": (NO_LICENCE, [
        {"kind": "code", "url": "https://raw.githubusercontent.com/christopherpadams/learningmicrometrics/"
         "68b2a9d78cf23d6dcf527000c66f1e9d28f1b80e/LMMwR.html", "dest": "", "stem": "LMMwR"},
    ]),
    "causal-inference-mixtape": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "scunning1975/mixtape", "ref": "master",
         "include": ["Do/*.do", "R/*.R", "python/*.py", "LICENSE", "training_biasadj.do"],
         "dest": ""},
    ]),
    "bekes-kezdi-data-analysis": ("MIT (see original/LICENSE)", [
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
}

NOTE = {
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
    lines += ["The code this book's StatsPAI version was written against, as published at "
              "the sources below. It is here to be read side by side with the chapter "
              "scripts one folder up; nothing in this repository imports it.", "",
              "Sources:", ""]
    lines += [f"- <{u}>" for u in urls]
    lines += ["", f"Licence: {licence}.", ""]
    if licence.startswith("no licence stated"):
        lines += ["The files are copied unchanged from the sources above so that they can be "
                  "read next to the StatsPAI version. The copyright stays with their authors; "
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
