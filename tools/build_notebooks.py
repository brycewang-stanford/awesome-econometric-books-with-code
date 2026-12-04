"""Turn the chapter scripts of a book into executed Jupyter notebooks.

    python tools/build_notebooks.py books/wooldridge-introductory-econometrics [ch02 ...]

Each ``chNN_*.py`` (jupytext percent format) becomes ``notebooks/chNN_*.ipynb``,
executed top to bottom so the outputs show on GitHub.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import jupytext
import nbformat
from nbconvert.preprocessors import ExecutePreprocessor

# A markdown link to a file of the book: not a web address, an anchor or an absolute path.
RELATIVE_LINK = re.compile(r"\]\((?!https?:|#|/|mailto:)([^)\s]+)\)")


def build(book: Path, only: list[str] | None = None) -> None:
    out_dir = book / "notebooks"
    out_dir.mkdir(exist_ok=True)
    for script in sorted(book.glob("ch[0-9][0-9]_*.py")):
        if only and script.name[:4] not in only:
            continue
        nb = jupytext.read(script)
        nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
        # Links in the scripts are relative to the book folder; notebooks sit one level down.
        for cell in nb.cells:
            if cell.cell_type == "markdown":
                cell.source = RELATIVE_LINK.sub(r"](../\1)", cell.source)
        ExecutePreprocessor(timeout=900, kernel_name="python3").preprocess(nb, {"metadata": {"path": str(book)}})
        target = out_dir / f"{script.stem}.ipynb"
        nbformat.write(nb, target)
        print(f"built {target.relative_to(book.parent.parent)}")


if __name__ == "__main__":
    args = sys.argv[1:]
    build(Path(args[0]) if args else Path("books/wooldridge-introductory-econometrics"), args[1:] or None)
