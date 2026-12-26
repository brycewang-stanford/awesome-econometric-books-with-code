"""Bring the code of our own book, *Causal Inference with AI Agents*, into
books/causal-inference-with-ai-agents/ from a checkout of its repository
(https://github.com/brycewang-stanford/statspai-book), which is only read.

    python tools/import_statspai_book.py ../statspai-book            # scripts, do-files, R, data
    python tools/import_statspai_book.py ../statspai-book --run [NN]  # and the executed notebooks
    python tools/import_statspai_book.py ../statspai-book --missing   # only notebooks not run yet

The chapters are the source: edit them in the book's repository, not here.

- chNN_<topic>.py  the Python cells of a chapter (jupytext percent format)
- stata/chNN.do    its Stata blocks, in order
- r/chNN.R         its R blocks, in order
- data/chNN/       the .dta files both read, from the book's own recipes
                   (``python tools/r_blocks.py --data`` there writes them to the cache)
- notebooks/       the Python scripts, executed; notebooks/zh/ has the Chinese
                   edition's notebooks
"""

from __future__ import annotations

import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import jupytext
import nbformat

ROOT = Path(__file__).resolve().parents[1]
BOOK = ROOT / "books" / "causal-inference-with-ai-agents"
CACHE = Path(os.environ.get("BOOK_DTA", Path.home() / ".cache/statspai-book/dta"))
SITE = "https://brycewang-stanford.github.io/statspai-book/chapters/"
NOT_RUN = {"en": "# Shown in the book but not run there.", "zh": "# 书中展示但未运行的代码。"}
SHOWN = {"en": "*Shown in the book, not run here:*", "zh": "*书中展示，此处不运行：*"}
# The one file a chapter reads from the book's repository.
RAW = "https://raw.githubusercontent.com/brycewang-stanford/statspai-book/main/"
# Lines a do-file needs and the page leaves out, because its text says them: the
# data set in use, and a command that Stata refuses on purpose (chapter 15).
DO_FIX = {"07": [("loneway y", "use trial07, clear\nloneway y"),
                 ("regress y treatment, vce(cluster cluster_id)\n\n* community command: ssc install boottest",
                  "use small07, clear\nregress y treatment, vce(cluster cluster_id)\n\n* community command: ssc install boottest"),
                 ("collapse (mean) y, by(pair", "use paired07, clear\ncollapse (mean) y, by(pair")],
          "09": [("* CUPED in two steps", "use ab09, clear\n\n* CUPED in two steps")],
          "27": [("stset survtime, failure(death)\n", "use nhefs27, clear\nstset survtime, failure(death)\n"),
                 ("expand survtime\n", "preserve\nexpand survtime\n"),
                 ("stteffects ra", "restore\nstteffects ra"),
                 ("stset month, failure(cause == 1)", "use cr27, clear\nstset month, failure(cause == 1)")],
          "32": [("eststo clear\n", "use castle, clear\neststo clear\n"),
                 ("estimates store m1    // after each reghdfe, as above\netable",
                  "forvalues i = 1/3 {\n    estimates restore est`i'\n    estimates store m`i'\n}\netable")],
          "16": [("use nsw16, clear\nteffects ipwra", "use nsw16, clear\n"
                  "* Stata declines here too: r(322), as the book explains\ncapture noisily teffects ipwra")],
          "15": [("teffects ipw (re78)", "* Stata declines: r(322), as the book explains\ncapture noisily teffects ipw (re78)")]}
FENCED = re.compile(r"^```(stata|r)\n(.*?)^```[ \t]*$", re.S | re.M)


def notebook_tool(src: Path):
    """The book's own tools/notebooks.py, which turns a chapter into cells."""
    spec = importlib.util.spec_from_file_location("book_notebooks", src / "tools" / "notebooks.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def notebook(tool, lang: str, path: str, number: str, where) -> nbformat.NotebookNode:
    cells = tool.build(lang, path, number, where)["cells"]
    out = []
    for i, cell in enumerate(cells):
        text = "".join(cell["source"]).replace('"../evaluation/', f'"{RAW}evaluation/')
        if cell["cell_type"] == "code" and "%pip install" in text:
            continue
        if cell["cell_type"] == "code" and NOT_RUN[lang] in text:   # shown, not run
            text = text.replace(NOT_RUN[lang] + "\n", "")
            out.append(nbformat.v4.new_markdown_cell(SHOWN[lang] + f"\n\n```python\n{text}\n```"))
        elif cell["cell_type"] == "code":
            out.append(nbformat.v4.new_code_cell(text))
        else:
            out.append(nbformat.v4.new_markdown_cell(text))
    for i, cell in enumerate(out):
        cell["id"] = f"c{i:03d}"
    return nbformat.v4.new_notebook(cells=out, metadata={
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python"}})


def blocks(text: str, lang: str) -> list[tuple[str, str]]:
    """(section heading, code) of the Stata or R blocks of a chapter."""
    text = re.sub(r"\A---\n.*?\n---\n", "", text, flags=re.S)
    found = []
    for m in FENCED.finditer(text):
        if m[1] != lang or re.match(r"(#.*\n)*(\w+::)?install[._]", m[2]):
            continue
        heads = [re.sub(r"\s*\{[^{}]*\}\s*$", "", h) for h in
                 re.findall(r"^#{1,3}\s+(.*?)\s*$", re.sub(r"^```.*?^```", "", text[:m.start()], flags=re.S | re.M), re.M)
                 if h not in ("Python (StatsPAI)", "Stata", "R")]
        found.append((heads[-1] if heads else "", m[2].rstrip("\n")))
    return found


def write_code(path: Path, title: str, url: str, found, mark: str, start: str) -> None:
    parts = [f"{mark} {title}\n{mark} {url}\n{start}"]
    last = None
    for head, code in found:
        parts.append((f"{mark} --- {head} ---\n" if head != last else "") + code + "\n")
        last = head
    path.write_text("\n".join(parts), encoding="utf-8")


def execute(nb_path: Path, python: str, lang: str, src: Path) -> str:
    """Run a notebook in place, from an empty folder, with the book's Python."""
    with tempfile.TemporaryDirectory() as tmp:
        if "statspai-book/chapters" in nb_path.read_text() or "statspai-book/zh" in nb_path.read_text():
            # chapters that read the book's own pages get a copy of them
            (Path(tmp) / "statspai-book").mkdir()
            pack = subprocess.run(["git", "-C", str(src), "archive", "HEAD", "chapters", "zh", "evaluation"],
                                  capture_output=True, check=True).stdout
            subprocess.run(["tar", "x", "-C", f"{tmp}/statspai-book"], input=pack, check=True)
        code = ("import sys,nbformat,time\nfrom nbclient import NotebookClient\n"
                "p=sys.argv[1];nb=nbformat.read(p,4);t=time.time()\n"
                "NotebookClient(nb,timeout=1500,kernel_name='python3',resources={'metadata':{'path':sys.argv[2]}}).execute()\n"
                "[c.metadata.pop('execution',None) for c in nb.cells]\n"
                # no folder of this machine in the printed warnings
                "import re\n"
                "for c in nb.cells:\n"
                "    for o in c.get('outputs',[]):\n"
                "        if 'text' in o: o['text']=re.sub(r'/[^\\s:]*/site-packages/','site-packages/',o['text'])\n"
                "nbformat.write(nb,p);print(round(time.time()-t))")
        env = {**os.environ, "OMP_NUM_THREADS": "2", "PATH": f"{Path(python).parent}:{os.environ['PATH']}"}
        for _ in range(4):               # a download may break off
            done = subprocess.run([python, "-c", code, str(nb_path), tmp], capture_output=True, text=True, env=env)
            if not re.search(r"URLError|ContentTooShort|ConnectionReset|IncompleteRead|RemoteDisconnected", done.stderr):
                break
        left = [p.name for p in Path(tmp).iterdir()]
    state = f"{done.stdout.strip()} s" if done.returncode == 0 else "FAILED " + done.stderr[-700:]
    return f"{lang} {nb_path.stem}: {state}" + (f"  wrote {left}" if left else "")


def main(argv: list[str]) -> int:
    src = Path(argv[0]).resolve()
    run = "--run" in argv or "--missing" in argv
    only = [a for a in argv[1:] if a.isdigit()]
    tool = notebook_tool(src)
    where = tool.label_pages()
    for d in ("stata", "r", "notebooks/zh", "data"):
        (BOOK / d).mkdir(parents=True, exist_ok=True)
    jobs = []
    for lang, path, number in tool.book_pages():
        if not number.isdigit() and not re.match(r"zh/\d\d-", path):
            continue                     # the appendices stay in the book's repository
        stem = Path(path).stem
        nn = stem[:2]
        if only and nn not in only:
            continue
        name = f"ch{nn}_" + stem[3:].replace("-", "_")
        nb = notebook(tool, lang, path, number, where)
        target = BOOK / "notebooks" / ("zh" if lang == "zh" else "") / f"{name}.ipynb"
        ran = target.exists() and re.search(r'"execution_count": \d', target.read_text(encoding="utf-8"))
        if "--run" in argv or run and not ran or not target.exists():
            nbformat.write(nb, target)
            jobs.append((target, lang))
        if lang == "zh":
            continue
        nb.metadata = {}
        body = jupytext.writes(nb, fmt="py:percent")
        body = re.sub(r"\A# ---\n.*?# ---\n\n", "", body, flags=re.S)
        (BOOK / f"{name}.py").write_text(re.sub(r'^(# %%.*?) id="c\d+"', r"\1", body, flags=re.M), encoding="utf-8")
        text = (src / path).read_text(encoding="utf-8")
        title = nb.cells[0].source.splitlines()[0].lstrip("# ")
        data = sorted((CACHE / nn).glob("*.dta"))
        if data:
            shutil.rmtree(BOOK / "data" / f"ch{nn}", ignore_errors=True)
            (BOOK / "data" / f"ch{nn}").mkdir()
            for f in data:
                shutil.copyfile(f, BOOK / "data" / f"ch{nn}" / f.name)
        run_from = "Run from the book's folder." if data else ""
        if found := blocks(text, "stata"):
            write_code(BOOK / "stata" / f"ch{nn}.do", title, SITE + stem + ".html", found, "*",
                       (f"* {run_from}\ncd data/ch{nn}\n" if data else ""))
            do = BOOK / "stata" / f"ch{nn}.do"
            code = do.read_text(encoding="utf-8")
            for old, new in DO_FIX.get(nn, []):
                assert code.count(old) == 1, (nn, old)
                code = code.replace(old, new)
            do.write_text(code, encoding="utf-8")
        if found := blocks(text, "r"):
            write_code(BOOK / "r" / f"ch{nn}.R", title, SITE + stem + ".html", found, "#",
                       (f'# {run_from}\nsetwd("data/ch{nn}")\n' if data else ""))
    if run:
        python = str(src / ".venv" / "bin" / "python")
        with ThreadPoolExecutor(4) as pool:
            for line in pool.map(lambda j: execute(j[0], python, j[1], src), jobs):
                print(line, flush=True)
    print("scripts", len(list(BOOK.glob("ch*.py"))), "| do", len(list(BOOK.glob("stata/*.do"))),
          "| R", len(list(BOOK.glob("r/*.R"))), "| dta", len(list(BOOK.glob("data/*/*.dta"))))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
