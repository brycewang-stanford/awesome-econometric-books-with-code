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
    "causal-inference-mixtape": ("MIT (see original/LICENSE)", [
        {"kind": "github", "repo": "scunning1975/mixtape", "ref": "master",
         "include": ["Do/*.do", "R/*.R", "python/*.py", "LICENSE", "training_biasadj.do"],
         "dest": ""},
    ]),
    "causal-inference-what-if": (NO_LICENCE, [
        {"kind": "zip", "url": "https://miguelhernan.org/s/stata_part2.zip", "dest": "stata"},
        {"kind": "zip", "url": "https://miguelhernan.org/s/Rcode_WhatIf_part2.zip", "dest": "r"},
        {"kind": "zip", "url": "https://miguelhernan.org/s/sas_part2.zip", "dest": "sas"},
        {"kind": "github", "repo": "jrfiedler/causal_inference_python_code", "ref": "master",
         "include": ["*.ipynb", "*.py", "README*"], "dest": "python"},
    ]),
    "chen-econometrics-stata": (NO_LICENCE, [
        {"kind": "rar", "dest": "",
         "url": "https://download.s21i.faiusr.com/9251154/0/0/ABUIABBQGAAgr4yjrQYoiJGD_Qc.rar"
                "?f=Data%20%26amp%3B%20Programs-%E6%9C%AC%E7%A7%91%E8%AE%A1%E9%87%8F-2e.rar"
                "&v=1706929483"},
    ]),
    "dogan-econometrics-with-python": (NO_LICENCE, [
        {"kind": "github", "repo": "osmdogan/Python_Book", "ref": "main",
         "include": ["*.qmd", "README*", "_quarto.yml"], "dest": ""},
    ]),
    "hansen-econometrics": (NO_LICENCE, [
        {"kind": "zip", "dest": "", "flat": True,
         "url": "https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Programs.zip"},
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
    "mostly-harmless-econometrics": (NO_LICENCE, [
        {"kind": "zip", "url": MIT_SITE + "inline-files/BRL_Moulton.zip", "dest": "BRL_Moulton"},
        {"kind": "file", "url": MIT_SITE + "inline-files/mmoulton_post.do",
         "dest": "mmoulton_post.do"},
        {"kind": "zip", "url": MIT_SITE + "inline-files/Lee2008%20%281%29.zip", "dest": ""},
        {"kind": "zip", "url": MIT_SITE + "inline-files/chapt4.zip", "dest": "chapt4"},
        {"kind": "zip", "url": MIT_SITE + "inline-files/njmin.zip", "dest": "njmin"},
        {"kind": "zip", "dest": "",
         "url": "https://www.dropbox.com/s/m6o0704ohzwep4s/outsourcingatwill_table7.zip?dl=1"},
    ]),
    "practical-introduction-rd": (NO_LICENCE, [
        {"kind": "github", "repo": "rdpackages-replication/CIT_2020_CUP", "ref": "main",
         "include": ["*.do", "*.R", "*.py", "README*"], "dest": "CIT_2020_CUP"},
        {"kind": "github", "repo": "rdpackages-replication/CIT_2024_CUP", "ref": "main",
         "include": ["*.do", "*.R", "*.py", "README*"], "dest": "CIT_2024_CUP"},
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
    "wooldridge-introductory-econometrics": (NO_LICENCE, [
        {"kind": "github", "repo": "danielbr2/U.FIE", "ref": "main",
         "include": ["*.py", "README*"], "dest": "upfie"},
    ]),
}

NOTE = {
    "wooldridge-introductory-econometrics":
        "The textbook has no official code. These are the Python scripts of Heiss and "
        "Brunner, *Using Python for Introductory Econometrics*, which works through the "
        "same examples.",
    "wooldridge-cross-section-panel":
        "The textbook has no official code. These are UCLA OARC's Stata textbook examples "
        "(first-edition numbering), saved as the commands and output shown on each page.",
    "the-effect":
        "The book's code is printed in the chapters, not published as files. Each file "
        "here is the code blocks of one chapter in one language, in page order.",
    "dogan-econometrics-with-python":
        "The book is written in Quarto: the Python code is in the chapter sources.",
    "mostly-harmless-econometrics":
        "The MHE Data Archive publishes data for most tables and code for a few.",
}


def download(url: str, tries: int = 4) -> bytes:
    # Dropbox answers a browser with a web page and anything else with the file
    agent = "Mozilla/5.0" if "dropbox.com" in url else UA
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
    if licence == NO_LICENCE:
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
