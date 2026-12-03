"""Make the Quarto version of the chapter scripts.

The chapter scripts ``../chNN_*.py`` (jupytext percent format) are the
source; this writes one ``chNN_*.qmd`` per script next to this file and the
chapter list of ``_quarto.yml``. Run it after editing a script, then
``quarto render`` here:

    python build.py
    quarto render          # or: quarto preview

It needs ``jupytext`` (``pip install jupytext``).
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BOOK = HERE.parent
# Files outside this folder are linked on GitHub, so the links work both in
# the .qmd files and in the rendered book.
GITHUB = "https://github.com/brycewang-stanford/awesome-econometric-books-with-code/blob/main/books/dogan-econometrics-with-python/"

# The scripts import dg_data and dgfit from the book folder; Quarto runs each
# chapter with this folder as the working directory.
SETUP = '```{python}\n#| include: false\nimport sys\nsys.path.insert(0, "..")\n```\n'


def convert(script: Path) -> str:
    text = subprocess.run(
        [sys.executable, "-m", "jupytext", "--quiet", "--to", "qmd", "--output", "-", str(script)],
        check=True, capture_output=True, text=True,
    ).stdout
    # Keep only the title of the jupytext header.
    m = re.match(r"---\n(.*?)\n---\n", text, re.S)
    title = re.search(r"^title: (.*)$", m.group(1), re.M).group(1)
    body = text[m.end():].lstrip("\n")
    # Relative links point into the book folder.
    body = re.sub(r"\]\((?!https?:|#)([^)]+)\)", lambda m: f"]({GITHUB}{m.group(1)})", body)
    return f"---\ntitle: {title}\n---\n\n{SETUP}\n{body}"


def main() -> None:
    scripts = sorted(BOOK.glob("ch[0-9][0-9]_*.py"))
    for script in scripts:
        (HERE / f"{script.stem}.qmd").write_text(convert(script), encoding="utf-8")
        print(f"{script.stem}.qmd")
    yml = HERE / "_quarto.yml"
    chapters = "".join(f"    - {s.stem}.qmd\n" for s in scripts)
    text = yml.read_text(encoding="utf-8")
    text = re.sub(r"(  chapters:\n    - index\.qmd\n)(    - ch.*\n)*", lambda m: m.group(1) + chapters, text)
    yml.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
