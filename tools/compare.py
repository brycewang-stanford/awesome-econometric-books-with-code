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
when StatsPAI and Stata use the same names; otherwise, in a model with factor
terms, the terms of the same variable are paired (``C(g)[T.b]`` with ``2.g``), and what is left by position
after the constant is set aside, so there the Python formula and the Stata
command must list the regressors in the same order.

A script may define ``PARITY_NOTES = {"ex8_4": "why it differs"}``; the notes
are printed in the report. It may also define ``PARITY_MC = {"ex2_3_rp": 1000}``
for scalars that are Monte Carlo estimates (a permutation p-value from R
draws): Stata and NumPy draw different random numbers, so these cannot be
identical; they get 🎲 when the two estimates are within three Monte Carlo
standard errors of each other (sqrt(2 p (1 - p) / R), at least 1 / R) and
❌ otherwise. A value ``("doubled", R)`` marks a two-sided p-value that is twice
the smaller one-sided one (Stata's ``permute``), whose variance is that of
twice a proportion of p / 2: sqrt(2 p (2 - p) / R), at least 2 / R.
A value ``("grid", step)`` instead of R marks the end point of a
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

Some examples have no unique answer: near-collinear regressors, a quantile
regression with several solutions, synthetic-control weights, a likelihood
that is flat in some direction. Two programs can then stop at different
coefficients with the same value of the objective. ``PARITY_OBJECTIVE =
{"ex9_3": "ex9_3_ll"}`` names, for such a fitted example, a scalar example of
the same chapter that holds the objective at the optimum (log likelihood,
sum of squared residuals, check function, pre-treatment MSPE). When the
coefficients differ (❌) but the objective is ✅ and N agrees, the example gets
🎯 (same optimum, no unique solution) instead of ❌. 🎯 is counted
apart from ✅; Δb and Δse still show the coefficient differences.

When the Stata command itself is wrong for an example (a documented bug, a
formula Stata gets wrong), or uses another definition than the book's own R
code, ``PARITY_REF = {"ex4_2": "r"}`` compares it with
``parity/r_results/chNN.csv`` instead (same columns as the Stata file,
written by the R scripts in ``r/``). The report names the reference in the
note; a chapter's notes should say why Stata is not used.

A chapter that stops because the network failed (a download timed out, a
server refused the connection or answered 5xx/429) is run again up to twice,
after 30 s and 120 s. If it still cannot download its data it is reported as
``NO DATA`` and ``PARITY.md`` is left as it was (an HTTP 403, a site that
refuses the download, is reported the same way without running again); under ``--new-only`` this
does not fail the run (CI prints a warning instead), since it says nothing
about StatsPAI. A connection is given up after 30 s and a download after 120 s
without data, and a host that has used up a chapter's retries is not tried
again for the book's other chapters.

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
import socket
import sys
import time
import traceback
import urllib.error
import urllib.parse
import urllib.request
import http.client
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


def _variables(term) -> tuple:
    """The variables a term is made of, without factor levels: ``C(g)[T.b]:x``
    (StatsPAI) and ``2.g#c.x`` (Stata) are both ``("g", "x")``."""
    parts = re.split(r":(?![^\[]*\])|#", str(term))
    out = []
    for part in parts:
        part = re.sub(r"\[[^\[\]]*\]$", "", part.strip())       # C(g)[T.b] -> C(g)
        m = re.match(r"C\(\s*([^,()]+?)\s*(,.*)?\)$", part)      # C(g, ...) -> g
        part = m.group(1) if m else re.sub(r"^(\d+[bno]*|c|co|o)\.", "", part)  # 2.g, c.x
        out.append(part)
    return tuple(sorted(v.lower() for v in out))


def _pair_by_variable(p_terms: list, s_terms: list) -> list:
    """Pair StatsPAI's terms with Stata's when their names differ.

    StatsPAI 1.61 lists the coefficients in the order of the formula; up to
    1.52 the ``C()`` terms came first, so the position alone does not
    identify a term. Terms of the same variables (as many on both sides) are
    paired with each other, in order; what is left is paired by position.
    """
    # A single Stata equation (``affairs:2.gender``) has no prefix in StatsPAI.
    eqs = {str(t).split(":")[0] for t in s_terms if ":" in str(t)} - {"/"}
    eq = eqs.pop() + ":" if len(eqs) == 1 else ""
    if any(str(t).startswith(eq) for t in p_terms):
        eq = ""

    def key(t):
        return _variables(str(t).removeprefix(eq))

    p_groups, s_groups = {}, {}
    for terms, groups in ((p_terms, p_groups), (s_terms, s_groups)):
        for t in terms:
            groups.setdefault(key(t), []).append(t)
    same = {k for k, v in p_groups.items() if len(v) == len(s_groups.get(k, []))}
    pairs = [pair for k in p_groups if k in same for pair in zip(p_groups[k], s_groups[k])]
    return pairs + list(zip([t for t in p_terms if key(t) not in same],
                            [t for t in s_terms if key(t) not in same]))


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
            ns.get("PARITY_ZERO", {}), ns.get("PARITY_OBJECTIVE", {}), ns.get("PARITY_REF", {}))


REF_NAME = {"r": "R"}
NET_RETRY = (30, 120)  # seconds to wait before running a chapter again after a network error


# A host that does not answer must not hold up the run: without these limits the
# loaders' own timeouts and retries add up to hours, once for every chapter.
CONNECT_TIMEOUT = 30   # seconds to wait for a connection
READ_TIMEOUT = 120     # seconds without a single byte before a download is given up
_connect = socket.create_connection
_hosts = {"last": None, "failed": set(), "dead": set()}


def _create_connection(address, timeout=socket._GLOBAL_DEFAULT_TIMEOUT, *args, **kwargs):
    """``socket.create_connection`` with the limits above, which refuses a host
    that has already used up the retries of an earlier chapter."""
    host = address[0]
    if host in _hosts["dead"]:
        raise ConnectionError(f"{host} did not answer for an earlier chapter; not tried again")
    _hosts["last"] = host
    limited = isinstance(timeout, (int, float))
    try:
        sock = _connect(address, min(timeout, CONNECT_TIMEOUT) if limited else CONNECT_TIMEOUT,
                        *args, **kwargs)
    except OSError:
        _hosts["failed"].add(host)
        raise
    sock.settimeout(min(timeout, READ_TIMEOUT) if limited else READ_TIMEOUT)
    return sock


def _refused(exc: BaseException) -> bool:
    """True for an HTTP 403: the site refuses the download (Harvard Dataverse
    answered every request this way while it was down on 2026-12-24)."""
    return isinstance(exc, urllib.error.HTTPError) and exc.code == 403


def _give_up_hosts(exc: BaseException) -> None:
    """After a chapter's last retry: do not wait for the same hosts again. An
    HTTP error is an answer, so it does not rule out the host's other files. A
    proxy is never given up: every other host is reached through it."""
    if not isinstance(exc, urllib.error.HTTPError):
        proxies = {urllib.parse.urlsplit(u if "://" in u else "//" + u).hostname
                   for u in urllib.request.getproxies().values()}
        _hosts["dead"] |= (_hosts["failed"] | {_hosts["last"]}) - proxies - {None}


def _network_error(exc: BaseException) -> bool:
    """True when the exception (or one it was raised from) is a failed download:
    a timeout, a refused or reset connection, a DNS failure, or an HTTP 5xx / 429 /
    403. An HTTP 404 is not: the file has moved and the data module must change."""
    seen = set()
    while exc is not None and id(exc) not in seen:
        seen.add(id(exc))
        if isinstance(exc, urllib.error.HTTPError):
            return exc.code >= 500 or exc.code == 429 or _refused(exc)
        if isinstance(exc, (urllib.error.URLError, TimeoutError, ConnectionError, socket.timeout,
                            socket.gaierror, http.client.IncompleteRead,
                            http.client.RemoteDisconnected)):
            return True
        if type(exc).__module__.startswith(("requests", "urllib3")) and any(
                k in type(exc).__name__ for k in ("Connection", "Timeout", "ReadTimeout")):
            return True
        exc = exc.__cause__ or exc.__context__
    return False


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
    # order StatsPAI lists the terms in does not matter), else variable by
    # variable, else by position.
    # Stata's 0/1 indicators may be factor terms (`1.Mon` for StatsPAI's `Mon`).
    s_plain = {t: t[2:] if isinstance(t, str) and t.startswith("1.") else t for t in s_terms}
    if set(p_terms) == set(s_terms):
        pairs = [(t, t) for t in s_terms]
    elif set(p_terms) == set(s_plain.values()) and len(set(s_plain.values())) == len(s_terms):
        pairs = [(s_plain[t], t) for t in s_terms]
    else:
        # Only a formula with factor terms has two possible orders; other tables
        # number their rows (`e1`, `e2`), and equal names there mean nothing.
        factors = any(re.search(r"\bC\(|\[", str(t)) for t in p_terms)
        pairs = _pair_by_variable(p_terms, s_terms) if factors else list(zip(p_terms, s_terms))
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


def compare_mc(eid: str, value: float, reps, st: pd.DataFrame, source: str = "Stata") -> dict:
    """A Monte Carlo p-value (within 3 Monte Carlo s.e.) or test-inversion CI end point."""
    s = st.loc[st["term"] == "_scalar", "b"]
    if not len(s):
        return {"id": eid, "kind": "scalar", "status": "❌", "note": f"no {source} value"}
    ref = float(s.iloc[0])
    diff = abs(value - ref)
    doubled = isinstance(reps, tuple) and reps[0] == "doubled"
    if doubled:  # ("doubled", R): p = 2 q, q a proportion of R draws
        reps = reps[1]
    if isinstance(reps, tuple):  # ("grid", step)
        bound = 3 * reps[1] + 1e-9
        return {"id": eid, "kind": "Monte Carlo", "terms": 1, "db": diff, "py": value, "stata": ref,
                "status": "🎲" if diff <= bound else "❌",
                "note": f"StatsPAI {value:.4g} vs {source} {ref:.4g}; |Δ| {diff:.3g} vs 3 grid steps {3 * reps[1]:.3g}"}
    p = min(max((ref + value) / 2, 0.0), 1.0)
    if doubled:
        bound = 3 * max(math.sqrt(2 * p * (2 - p) / reps), 2 / reps)
    else:
        bound = 3 * max(math.sqrt(2 * p * (1 - p) / reps), 1 / reps)
    status = "🎲" if diff <= bound else "❌"
    return {"id": eid, "kind": "Monte Carlo", "terms": 1, "db": diff, "py": value, "stata": ref,
            "status": status,
            "note": f"StatsPAI {value:.4g} vs {source} {ref:.4g}; |Δ| {diff:.3g} vs 3 MC s.e. {bound:.3g} (R = {reps})"}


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
    socket.create_connection = _create_connection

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
    total = {"✅": 0, "⚠️": 0, "❌": 0, "🎲": 0, "🎯": 0}
    used_zero = used_obj = used_ref = False
    no_data = []
    for script in sorted(book.glob("ch[0-9][0-9]_*.py")):
        chapter = script.name[:4]
        if only and chapter not in only:
            continue
        csv = book / "parity" / "stata_results" / f"{chapter}.csv"
        if not csv.exists():
            print(f"[skip] {script.name}: no Stata results ({csv.name})")
            continue
        stata = pd.read_csv(csv)
        for attempt in range(len(NET_RETRY) + 1):
            _hosts["last"], _hosts["failed"] = None, set()
            try:
                examples, notes, mc, mcmc, zero, objective, ref = run_chapter(script)
                err = None
                break
            except BaseException as exc:  # noqa: BLE001 - report it and go on with the next chapter
                if isinstance(exc, KeyboardInterrupt):
                    raise
                err = exc
                if not _network_error(exc):
                    break
                if _refused(exc) or attempt == len(NET_RETRY) or "not tried again" in str(exc):
                    _give_up_hosts(exc)
                    break
                print(f"{script.name}: network error ({type(exc).__name__}: {exc});"
                      f" running it again in {NET_RETRY[attempt]} s")
                time.sleep(NET_RETRY[attempt])
        if err is not None:
            traceback.print_exception(err)
            print(f"{script.name}: stopped with {type(err).__name__}: {err}")
            (no_data if _network_error(err) else crashed).append(script.name)
            continue
        ref_tables = {}
        for eid, src in ref.items():
            path = book / "parity" / f"{src}_results" / f"{chapter}.csv"
            if src not in ref_tables:
                ref_tables[src] = pd.read_csv(path) if path.exists() else None
        rows = []
        for eid, obj in examples.items():
            src = ref.get(eid)
            if src is not None:
                used_ref = True
                table = ref_tables[src]
                st = pd.DataFrame(columns=stata.columns) if table is None else table[table["id"] == eid]
                if st.empty:
                    rows.append({"id": eid, "status": "❌", "note": f"missing in {src}_results/{chapter}.csv"})
                    continue
            else:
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
                rows.append(compare_mc(eid, val, mc[eid], st, "R" if src == "r" else src or "Stata"))
            elif val is not None:
                rows.append(compare_scalar(eid, val, st))
            else:
                rows.append({"id": eid, "status": "❌", "note": f"cannot read {type(obj).__name__}"})
        for eid in sorted(set(stata["id"]) - set(examples)):
            rows.append({"id": eid, "status": "❌", "note": "missing in StatsPAI script"})
        by_id = {r["id"]: r for r in rows}
        for eid, obj_id in objective.items():
            r, o = by_id.get(eid), by_id.get(obj_id)
            if r is None:
                continue
            used_obj = True
            if o is None:
                r.update(status="❌", note=f"PARITY_OBJECTIVE names `{obj_id}`, which the chapter does not compare")
            elif r["status"] == "❌" and o["status"] == "✅" and r.get("n_ok", True) and "db" in r:
                r.update(status="🎯", note=f"same optimum: objective `{obj_id}` agrees (Δ {_fmt(o.get('db'))});"
                                          " the solutions differ")
        for eid, src in ref.items():
            if eid in by_id:
                by_id[eid]["note"] = "; ".join(
                    x for x in (f"compared with {REF_NAME.get(src, src)}, not Stata", by_id[eid].get("note")) if x)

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
    if total["🎯"]:
        summary = summary[:-2] + f" · {total['🎯']} 🎯**"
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
    if used_obj:
        lines[header_len - 2] += (" 🎯: the coefficients have no unique value (near-collinear"
                                  " regressors, several solutions, a flat likelihood) and the two"
                                  " programs stop at different ones, but at the same optimum: the"
                                  " objective named in the chapter's `PARITY_OBJECTIVE` is ✅.")
    if used_ref:
        lines[header_len - 2] += (" Where the Stata command itself is wrong, or uses another"
                                  " definition than the book's own R code (see the note), the"
                                  " example is compared with R instead (`parity/r_results/`, listed"
                                  " in the chapter's `PARITY_REF`).")
    lines.insert(header_len, summary + "\n")
    if only:
        print("\n".join(l for l in lines if l.startswith("| `") and "✅" not in l))
    elif crashed or no_data:
        print(f"PARITY.md not rewritten: {len(crashed) + len(no_data)} chapter(s) stopped with an error")
    else:
        report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(summary)
    for name in crashed:
        print(f"STOPPED: {name}")
    for name in no_data:
        print(f"NO DATA: {name} (download failed)")
    for item in new_fail:
        print(f"NEW ❌: {item}")
    for item in fixed:
        print(f"FIXED (was ❌ in PARITY.md): {item}")
    if crashed:
        return 1
    if new_only:
        return 1 if new_fail else 0
    if no_data:
        return 1
    return 1 if total["❌"] else 0


if __name__ == "__main__":
    args = sys.argv[1:]
    new_only = "--new-only" in args
    args = [a for a in args if a != "--new-only"]
    book_dir = Path(args[0]) if args else Path("books/wooldridge-introductory-econometrics")
    sys.exit(main(book_dir, args[1:] or None, new_only))
