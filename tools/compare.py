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
do-files in ``stata/`` through ``tools/parity.do``. Terms are matched by name
when StatsPAI and Stata use the same names; otherwise by position after the
constant is set aside, so the Python formula and the Stata command must list
the regressors in the same order.

A script may define ``PARITY_NOTES = {"ex8_4": "why it differs"}``; the notes
are printed in the report. It may also define ``PARITY_MC = {"ex2_3_rp": 1000}``
for scalars that are Monte Carlo estimates (a permutation p-value from R
draws): Stata and NumPy draw different random numbers, so these cannot be
identical; they get 🎲 when the two estimates are within three Monte Carlo
standard errors of each other (sqrt(2 p (1 - p) / R), at least 1 / R) and
❌ otherwise. A value ``("grid", step)`` instead of R marks the end point of a
confidence interval found by inverting such tests over a grid of the given
step: it gets 🎲 within three grid steps. 🎲 is counted apart from ✅.

MCMC output (posterior means) is listed in ``PARITY_MCMC = {"ex3_2": True}``.
The example is a fitted Bayesian result: its posterior means (``params``) are
compared with Stata's (``pmcmc`` in the do-file, after ``bayes:`` or
``bayesmh``), term by term, within three Monte Carlo standard errors of the
difference, 3 * sqrt(MCSE_StatsPAI^2 + MCSE_Stata^2). StatsPAI's MCSEs are
read from ``result.tidy()["mcse"]``; a dict ``{"term": mcse}`` in place of
``True`` gives them directly. Such results get 🎲 or ❌, never ✅.

A term that is zero by construction (the constant of a regression of
residuals on their lag, the mean of Poisson score residuals) is rounding
noise on both sides, and its relative difference means nothing.
``PARITY_ZERO = {"ex10_6_ar1": {"_cons": "se"}}`` lists such terms by their
Stata name, each with the scale its difference (coefficient and standard
error) is divided by instead of the Stata value: a number, ``"se"`` (the
term's own Stata standard error) or the name of another term of the example
(that term's Stata value, e.g. ``"rmse"``). The other terms are compared as
usual.

The report goes to ``parity/PARITY.md``. The exit code is 1 when any example
fails (❌) or a chapter script stops with an error; a chapter that stops is
reported and the other chapters still run, but ``PARITY.md`` is then left as it
was.

``--new-only`` (used by CI): the exit code is 1 only for a ❌ that the
``PARITY.md`` found on disk before the run does not already record as ❌, and
for a chapter that stops with an error. Known differences between StatsPAI and
Stata, recorded in the committed reports, then do not fail the run; examples
that pass now but are ❌ in the report are listed, to rerun and commit.
"""

from __future__ import annotations

import math
import os
import re
import contextlib
import io
import runpy
import sys
import traceback
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

CONST = {"Intercept", "const", "_cons", "(Intercept)"}
# Auxiliary parameters that StatsPAI reports beside the regressors but that
# Stata keeps in another equation (or reports on another scale).
AUX = {"sigma", "mills:lambda", "ln_sigma", "lnsigma", "rho", "alpha", "lnalpha"}
EX_ID = re.compile(r"^(ex|sec)\d+[a-z]?_\d+[A-Za-z0-9_]*$")  # ex2_4a, sec5_3, ex2a_1 (appendix 2A)

TOL_OK = 1e-4  # relative difference regarded as identical (float storage in .dta)
TOL_WARN = 1e-2


def _eq_cons(term) -> str:
    """An equation's constant under Stata's name: ``eq:Intercept`` (StatsPAI
    1.48.0 on), ``eq:const`` -> ``eq:_cons``; other terms unchanged."""
    pre, sep, last = str(term).rpartition(":")
    return f"{pre}:_cons" if sep and pre and last in CONST else term


def _rel(a: float, b: float) -> float:
    a_nan, b_nan = math.isnan(a), math.isnan(b)
    if a_nan or b_nan:
        # Missing on both sides (an omitted term, an s.e. neither program
        # reports) is agreement; missing on one side only is a difference.
        return 0.0 if a_nan and b_nan else math.inf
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
    return (examples, ns.get("PARITY_NOTES", {}), ns.get("PARITY_MC", {}), ns.get("PARITY_MCMC", {}),
            ns.get("PARITY_ZERO", {}))


def _scaled(a: float, b: float, scale: float) -> float:
    """Difference of a zero-by-construction term on a declared scale."""
    if math.isnan(a) or math.isnan(b):
        return _rel(a, b)
    return abs(a - b) / abs(scale)


def compare_model(eid: str, model, st: pd.DataFrame, zero: dict | None = None) -> dict:
    rows = st[~st["term"].isin(["_N", "_scalar"])]
    s_terms = [t for t in rows["term"] if t != "_cons"]
    s_b = dict(zip(rows["term"], rows["b"]))
    s_se = dict(zip(rows["term"], rows["se"]))

    p_b = pd.Series(model.params, dtype=float)
    p_se = pd.Series(model.std_errors, dtype=float).reindex(p_b.index)
    p_b.index = p_se.index = [_eq_cons(t) for t in p_b.index]
    p_terms = [t for t in p_b.index if t not in CONST and t not in AUX]
    p_const = next((t for t in p_b.index if t in CONST), None)

    out = {"id": eid, "kind": type(model).__name__, "terms": len(p_terms)}
    if len(p_terms) != len(s_terms):
        out.update(status="❌", note=f"{len(p_terms)} StatsPAI terms vs {len(s_terms)} Stata terms")
        return out

    # Pair by name when both sides use the same names (so a change in the
    # order StatsPAI lists the terms in does not matter), else by position.
    # Stata's 0/1 indicators may be factor terms (`1.Mon` for StatsPAI's `Mon`).
    s_plain = {t: t[2:] if isinstance(t, str) and t.startswith("1.") else t for t in s_terms}
    if set(p_terms) == set(s_terms):
        pairs = [(t, t) for t in s_terms]
    elif set(p_terms) == set(s_plain.values()) and len(set(s_plain.values())) == len(s_terms):
        pairs = [(s_plain[t], t) for t in s_terms]
    else:
        pairs = list(zip(p_terms, s_terms))
    if p_const is not None and "_cons" in s_b:
        pairs.append((p_const, "_cons"))
    zero = zero or {}
    unknown = set(zero) - {s for _, s in pairs}
    if unknown:
        out.update(status="❌", note=f"PARITY_ZERO names terms Stata does not report: {', '.join(sorted(unknown))}")
        return out

    def scale(s):
        z = zero[s]
        return s_se[s] if z == "se" else (abs(s_b[z]) if isinstance(z, str) else float(z))

    def diff(a, b, s):
        return _scaled(a, b, scale(s)) if s in zero else _rel(a, b)

    db = max(diff(p_b[p], s_b[s], s) for p, s in pairs)
    dse = max(diff(p_se[p], s_se[s], s) for p, s in pairs)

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


def compare_mc(eid: str, value: float, reps, st: pd.DataFrame) -> dict:
    """A Monte Carlo p-value (within 3 Monte Carlo s.e.) or test-inversion CI end point."""
    s = st.loc[st["term"] == "_scalar", "b"]
    if not len(s):
        return {"id": eid, "kind": "scalar", "status": "❌", "note": "no Stata value"}
    ref = float(s.iloc[0])
    diff = abs(value - ref)
    if isinstance(reps, tuple):  # ("grid", step)
        bound = 3 * reps[1] + 1e-9
        return {"id": eid, "kind": "Monte Carlo", "terms": 1, "db": diff, "py": value, "stata": ref,
                "status": "🎲" if diff <= bound else "❌",
                "note": f"StatsPAI {value:.4g} vs Stata {ref:.4g}; |Δ| {diff:.3g} vs 3 grid steps {3 * reps[1]:.3g}"}
    p = min(max((ref + value) / 2, 0.0), 1.0)
    bound = 3 * max(math.sqrt(2 * p * (1 - p) / reps), 1 / reps)
    status = "🎲" if diff <= bound else "❌"
    return {"id": eid, "kind": "Monte Carlo", "terms": 1, "db": diff, "py": value, "stata": ref,
            "status": status,
            "note": f"StatsPAI {value:.4g} vs Stata {ref:.4g}; |Δ| {diff:.3g} vs 3 MC s.e. {bound:.3g} (R = {reps})"}


def compare_mcmc(eid: str, model, mcse, st: pd.DataFrame) -> dict:
    """Posterior means within three Monte Carlo s.e. of the difference."""
    rows = st[~st["term"].isin(["_N", "_scalar"])]
    s_terms = [t for t in rows["term"] if t != "_cons"]
    s_b = dict(zip(rows["term"], rows["b"]))
    s_se = dict(zip(rows["term"], rows["se"]))
    p_b = pd.Series(model.params, dtype=float)
    if mcse is True:
        tidy = model.tidy()
        p_se = pd.Series(tidy["mcse"].to_numpy(dtype=float), index=tidy["term"])
    else:
        p_se = pd.Series(mcse, dtype=float)
    p_terms = [t for t in p_b.index if t not in CONST]
    p_const = next((t for t in p_b.index if t in CONST), None)
    out = {"id": eid, "kind": "MCMC", "terms": len(p_terms)}
    if len(p_terms) != len(s_terms):
        out.update(status="❌", note=f"{len(p_terms)} StatsPAI terms vs {len(s_terms)} Stata terms")
        return out
    pairs = [(t, t) for t in s_terms] if set(p_terms) == set(s_terms) else list(zip(p_terms, s_terms))
    if p_const is not None and "_cons" in s_b:
        pairs.append((p_const, "_cons"))
    missing = [p for p, _ in pairs if p not in p_se.index or not np.isfinite(p_se[p])]
    if missing:
        out.update(status="❌", note=f"no StatsPAI MCSE for {', '.join(missing)}")
        return out
    diffs = [abs(p_b[p] - s_b[s]) for p, s in pairs]
    zs = [d / max(math.sqrt(p_se[p] ** 2 + s_se[s] ** 2), 1e-300) for d, (p, s) in zip(diffs, pairs)]
    # max() skips a NaN that is not the first item: a NaN mean or MCSE is a difference
    diffs = [math.inf if math.isnan(d) else d for d in diffs]
    zs = [math.inf if math.isnan(z) else z for z in zs]
    n_st = st.loc[st["term"] == "_N", "b"]
    n_ok = True
    if len(n_st) and _nobs(model) is not None:
        n_ok = int(round(n_st.iloc[0])) == _nobs(model)
    status = "🎲" if max(zs) <= 3 and n_ok else "❌"
    out.update(terms=len(pairs), db=max(diffs), n=_nobs(model), n_ok=n_ok, status=status,
               note=f"posterior means: largest |Δ| / MCSE of the difference {max(zs):.2f} (limit 3)")
    return out


def read_report(path: Path) -> dict:
    """Status of every example in a PARITY.md: {(chapter stem, id): status}."""
    status, chapter = {}, None
    if not path.exists():
        return status
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            chapter = line[3:].strip()
        elif line.startswith("| `") and chapter:
            cells = [c.strip() for c in line.split("|")]
            # | `id` | Result | Terms | Δb | Δse | N | Status | Note |
            if len(cells) > 7:
                status[(chapter, cells[1].strip("`"))] = cells[7]
    return status


def _fmt(x) -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return ""
    if isinstance(x, float) and math.isinf(x):
        return "NaN on one side"
    return f"{x:.1e}" if x else "0"


def main(book: Path, only: list[str] | None = None, new_only: bool = False) -> int:
    book = book.resolve()
    report = book / "parity" / "PARITY.md"
    known = read_report(report)
    crashed, new_fail, fixed = [], [], []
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
    header_len = len(lines)
    total = {"✅": 0, "⚠️": 0, "❌": 0, "🎲": 0}
    used_zero = False
    for script in sorted(book.glob("ch[0-9][0-9]_*.py")):
        chapter = script.name[:4]
        if only and chapter not in only:
            continue
        csv = book / "parity" / "stata_results" / f"{chapter}.csv"
        if not csv.exists():
            print(f"[skip] {script.name}: no Stata results ({csv.name})")
            continue
        stata = pd.read_csv(csv)
        try:
            examples, notes, mc, mcmc, zero = run_chapter(script)
        except BaseException as exc:  # noqa: BLE001 - report it and go on with the next chapter
            if isinstance(exc, KeyboardInterrupt):
                raise
            traceback.print_exc()
            print(f"{script.name}: stopped with {type(exc).__name__}: {exc}")
            crashed.append(script.name)
            continue
        rows = []
        for eid, obj in examples.items():
            st = stata[stata["id"] == eid]
            if st.empty:
                rows.append({"id": eid, "status": "❌", "note": "missing in Stata run"})
                continue
            model = _as_model(obj)
            if model is not None and eid in mcmc:
                rows.append(compare_mcmc(eid, model, mcmc[eid], st))
                continue
            if model is not None:
                used_zero |= eid in zero
                rows.append(compare_model(eid, model, st, zero.get(eid)))
                continue
            val = _as_scalar(obj)
            if val is not None and eid in mc:
                rows.append(compare_mc(eid, val, mc[eid], st))
            elif val is not None:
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
            was = known.get((script.stem, r["id"]))
            if r["status"] == "❌" and was != "❌":
                new_fail.append(f"{script.stem} {r['id']} (was {was or 'not in PARITY.md'})")
            elif r["status"] != "❌" and was == "❌":
                fixed.append(f"{script.stem} {r['id']} (now {r['status']})")
            n = r.get("n")
            n_txt = "" if n is None else (f"{n}" if r.get("n_ok", True) else f"{n} ≠ Stata")
            lines.append(
                f"| `{r['id']}` | {r.get('kind', '')} | {r.get('terms', '')} | {_fmt(r.get('db'))} "
                f"| {_fmt(r.get('dse'))} | {n_txt} | {r['status']} | {r.get('note', '')} |"
            )
        lines.append("")
        print(f"{script.name}: " + " ".join(f"{r['id']}{r['status']}" for r in rows))

    summary = f"**{total['✅']} ✅ · {total['⚠️']} ⚠️ · {total['❌']} ❌**"
    if total["🎲"]:
        summary = summary[:-2] + f" · {total['🎲']} 🎲**"
        lines[header_len - 2] += (" 🎲: a Monte Carlo number within Monte Carlo error of Stata's:"
                                  " a permutation p-value within three Monte Carlo standard errors,"
                                  " or the end point of a test-inversion confidence interval within"
                                  " three grid steps, or MCMC posterior means within three Monte Carlo"
                                  " standard errors of the difference (Δb is then the absolute"
                                  " difference).")
    if used_zero:
        lines[header_len - 2] += (" A term that is zero by construction (listed in the chapter's"
                                  " `PARITY_ZERO`) has its differences divided by a declared scale"
                                  " (a standard error, a standard deviation, an RMSE) instead of by"
                                  " its own Stata value, which is rounding noise.")
    lines.insert(header_len, summary + "\n")
    if only:
        print("\n".join(l for l in lines if l.startswith("| `") and "✅" not in l))
    elif crashed:
        print(f"PARITY.md not rewritten: {len(crashed)} chapter(s) stopped with an error")
    else:
        report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(summary)
    for name in crashed:
        print(f"STOPPED: {name}")
    for item in new_fail:
        print(f"NEW ❌: {item}")
    for item in fixed:
        print(f"FIXED (was ❌ in PARITY.md): {item}")
    if crashed:
        return 1
    if new_only:
        return 1 if new_fail else 0
    return 1 if total["❌"] else 0


if __name__ == "__main__":
    args = sys.argv[1:]
    new_only = "--new-only" in args
    args = [a for a in args if a != "--new-only"]
    book_dir = Path(args[0]) if args else Path("books/wooldridge-introductory-econometrics")
    sys.exit(main(book_dir, args[1:] or None, new_only))
