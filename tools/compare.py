"""Compare every StatsPAI example of a book against the Stata reference run.

Usage
-----
    python tools/compare.py books/wooldridge-introductory-econometrics [ch04 ch05 ...]

Naming chapters runs only those and prints the result without rewriting
``parity/PARITY.md``.

How it works
------------
Each chapter script (``chNN_*.py`` in the book folder) is executed. Every
top-level variable named like an example id (``ex2_3``, ``ex8_4_bp``, ...) is
collected:

* a fitted model (anything with ``params`` and ``std_errors``) is compared
  term by term (coefficients, standard errors, N);
* a test result (a dict with ``statistic``), a ``lincom`` dict (``estimate``)
  or a plain number is compared as one scalar.

The Stata numbers come from ``parity/stata_results/chNN.csv``, written by the
do-files in ``stata/`` through ``tools/parity.do``. Terms are matched by
position after the constant is set aside, so the Python formula and the Stata
command must list the regressors in the same order.

A script may define ``PARITY_NOTES = {"ex8_4": "why it differs"}``; the notes
are printed in the report. The report goes to ``parity/PARITY.md``. The exit code is 1 when any example
fails.
"""

from __future__ import annotations

import math
import os
import re
import contextlib
import io
import runpy
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

CONST = {"Intercept", "const", "_cons", "(Intercept)"}
# Auxiliary parameters that StatsPAI reports beside the regressors but that
# Stata keeps in another equation (or reports on another scale).
AUX = {"sigma", "lambda (IMR)", "ln_sigma", "lnsigma", "rho", "alpha", "lnalpha"}
EX_ID = re.compile(r"^(ex|sec)\d+_\d+[A-Za-z0-9_]*$")

TOL_OK = 1e-4  # relative difference regarded as identical (float storage in .dta)
TOL_WARN = 1e-2


def _rel(a: float, b: float) -> float:
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(b), 1e-12)


def _as_model(obj):
    if hasattr(obj, "params") and hasattr(obj, "std_errors"):
        return obj
    return None


def _as_scalar(obj):
    if isinstance(obj, bool):
        return None
    if isinstance(obj, (int, float, np.integer, np.floating)):
        return float(obj)
    if isinstance(obj, dict):
        for key in ("statistic", "estimate"):
            if key in obj and isinstance(obj[key], (int, float, np.integer, np.floating)):
                return float(obj[key])
    return None


def _nobs(model):
    for attr in ("nobs", "n_obs"):
        v = getattr(model, attr, None)
        if v is not None:
            try:
                return int(v)
            except (TypeError, ValueError):
                pass
    return None


def run_chapter(script: Path) -> dict:
    """Execute a chapter script and return its example objects."""
    old = Path.cwd()
    os.chdir(script.parent)
    try:
        with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("ignore")
            ns = runpy.run_path(str(script), run_name="__main__")
    finally:
        os.chdir(old)
    examples = {k: v for k, v in ns.items() if EX_ID.match(k)}
    return examples, ns.get("PARITY_NOTES", {})


def compare_model(eid: str, model, st: pd.DataFrame) -> dict:
    rows = st[~st["term"].isin(["_N", "_scalar"])]
    s_terms = [t for t in rows["term"] if t != "_cons"]
    s_b = dict(zip(rows["term"], rows["b"]))
    s_se = dict(zip(rows["term"], rows["se"]))

    p_b = pd.Series(model.params, dtype=float)
    p_se = pd.Series(model.std_errors, dtype=float).reindex(p_b.index)
    p_terms = [t for t in p_b.index if t not in CONST and t not in AUX]
    p_const = next((t for t in p_b.index if t in CONST), None)

    out = {"id": eid, "kind": type(model).__name__, "terms": len(p_terms)}
    if len(p_terms) != len(s_terms):
        out.update(status="❌", note=f"{len(p_terms)} StatsPAI terms vs {len(s_terms)} Stata terms")
        return out

    pairs = list(zip(p_terms, s_terms))
    if p_const is not None and "_cons" in s_b:
        pairs.append((p_const, "_cons"))
    db = max(_rel(p_b[p], s_b[s]) for p, s in pairs)
    dse = max(_rel(p_se[p], s_se[s]) for p, s in pairs)

    n_st = st.loc[st["term"] == "_N", "b"]
    n_ok = True
    if len(n_st) and _nobs(model) is not None:
        n_ok = int(round(n_st.iloc[0])) == _nobs(model)

    worst = max(db, dse)
    status = "✅" if worst <= TOL_OK and n_ok else ("⚠️" if worst <= TOL_WARN and n_ok else "❌")
    out.update(terms=len(pairs), db=db, dse=dse, n=_nobs(model), n_ok=n_ok, status=status, note="")
    return out


def compare_scalar(eid: str, value: float, st: pd.DataFrame) -> dict:
    s = st.loc[st["term"] == "_scalar", "b"]
    if not len(s):
        return {"id": eid, "kind": "scalar", "status": "❌", "note": "no Stata value"}
    d = _rel(value, float(s.iloc[0]))
    status = "✅" if d <= TOL_OK else ("⚠️" if d <= TOL_WARN else "❌")
    return {"id": eid, "kind": "scalar", "terms": 1, "db": d, "py": value,
            "stata": float(s.iloc[0]), "status": status, "note": ""}


def _fmt(x) -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return ""
    return f"{x:.1e}" if x else "0"


def main(book: Path, only: list[str] | None = None) -> int:
    book = book.resolve()
    sys.path.insert(0, str(book))
    import matplotlib

    matplotlib.use("Agg")

    lines = [
        f"# Parity report: StatsPAI vs Stata",
        "",
        "Generated by `python tools/compare.py` from the chapter scripts and the",
        "Stata 18 reference run (`stata/*.do`). Δb and Δse are the largest",
        "relative differences over the terms of the example (constant included).",
        f"✅ ≤ {TOL_OK:g} (identical up to the float storage of `.dta` data), "
        f"⚠️ ≤ {TOL_WARN:g}, ❌ otherwise.",
        "",
    ]
    total = {"✅": 0, "⚠️": 0, "❌": 0}
    for script in sorted(book.glob("ch[0-9][0-9]_*.py")):
        chapter = script.name[:4]
        if only and chapter not in only:
            continue
        csv = book / "parity" / "stata_results" / f"{chapter}.csv"
        if not csv.exists():
            print(f"[skip] {script.name}: no Stata results ({csv.name})")
            continue
        stata = pd.read_csv(csv)
        examples, notes = run_chapter(script)
        rows = []
        for eid, obj in examples.items():
            st = stata[stata["id"] == eid]
            if st.empty:
                rows.append({"id": eid, "status": "❌", "note": "missing in Stata run"})
                continue
            model = _as_model(obj)
            if model is not None:
                rows.append(compare_model(eid, model, st))
                continue
            val = _as_scalar(obj)
            if val is not None:
                rows.append(compare_scalar(eid, val, st))
            else:
                rows.append({"id": eid, "status": "❌", "note": f"cannot read {type(obj).__name__}"})
        for eid in sorted(set(stata["id"]) - set(examples)):
            rows.append({"id": eid, "status": "❌", "note": "missing in StatsPAI script"})

        lines += [f"## {script.stem}", "",
                  "| Example | Result | Terms | Δb | Δse | N | Status | Note |",
                  "|---|---|---:|---:|---:|---:|:-:|---|"]
        for r in rows:
            if r["id"] in notes:
                r["note"] = "; ".join(x for x in (r.get("note"), notes[r["id"]]) if x)
            total[r["status"]] += 1
            n = r.get("n")
            n_txt = "" if n is None else (f"{n}" if r.get("n_ok", True) else f"{n} ≠ Stata")
            lines.append(
                f"| `{r['id']}` | {r.get('kind', '')} | {r.get('terms', '')} | {_fmt(r.get('db'))} "
                f"| {_fmt(r.get('dse'))} | {n_txt} | {r['status']} | {r.get('note', '')} |"
            )
        lines.append("")
        print(f"{script.name}: " + " ".join(f"{r['id']}{r['status']}" for r in rows))

    summary = f"**{total['✅']} ✅ · {total['⚠️']} ⚠️ · {total['❌']} ❌**"
    lines.insert(7, summary + "\n")
    if only:
        print("\n".join(l for l in lines if l.startswith("| `") and "✅" not in l))
    else:
        (book / "parity" / "PARITY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(summary)
    return 1 if total["❌"] else 0


if __name__ == "__main__":
    args = sys.argv[1:]
    book_dir = Path(args[0]) if args else Path("books/wooldridge-introductory-econometrics")
    sys.exit(main(book_dir, args[1:] or None))
