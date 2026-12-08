"""The simulated data sets of Hardin and Hilbe's do-files, drawn in Python.

The book's do-files draw their synthetic data with Stata's random-number
generator (``set seed``, ``rnormal()``, ``rpoisson()``, ...). Stata and
NumPy draw different numbers, so each data set is drawn here once, with a
fixed NumPy seed and the same design, and the Stata reference run reads the
same numbers from CSV (``python glm4_data.py`` or ``python hhsim.py`` writes
them to ``<cache>/sim``). The fitted values therefore differ from the
book's printed ones by sampling noise, but StatsPAI and Stata see identical
data.

    from hhsim import data
    df = data("igauss")
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from glm4_data import CACHE

SIMS = {}


def sim(f):
    SIMS[f.__name__] = f
    return f


@sim
def igauss() -> pd.DataFrame:
    """igauss.do lines 22-30: inverse Gaussian outcome, canonical link."""
    rng = np.random.default_rng(12345)
    n = 25000
    x1 = np.abs(rng.standard_normal(n))
    x2 = np.abs(rng.standard_normal(n))
    eta = 1 + 0.5 * x1 + 0.25 * x2
    mu = 1 / np.sqrt(eta)
    xig = rng.wald(mu, 1 / 0.25)  # rigaussian(mu, lambda = 4)
    return pd.DataFrame({"x1": x1, "x2": x2, "xig": xig})


@sim
def paper() -> pd.DataFrame:
    """nonlogit.do lines 81-124: Famoye's paper damage data (typed in, not drawn),
    with the dummies of ``tabulate tpaper, gen(T)`` and ``tabulate rep, gen(R)``."""
    rows = """1 1 1 120 187 1|1 2 1 145 181 1|1 3 1 123 184 1|1 1 2 60 184 2|1 2 2 85 191 2|1 3 2 113 171 2|
    1 1 3 35 179 3|1 2 3 23 181 3|1 3 3 33 179 3|1 1 4 5 178 4|1 2 4 40 184 4|1 3 4 18 171 4|1 1 5 66 182 5|
    1 2 5 104 186 5|1 3 5 106 181 5|2 1 1 97 187 6|2 2 1 128 173 6|2 3 1 112 179 6|2 1 2 85 186 7|2 2 2 95 167 7|
    2 3 2 137 194 7|2 1 3 72 190 8|2 2 3 89 184 8|2 3 3 92 192 8|2 1 4 49 188 9|2 2 4 50 187 9|2 3 4 65 186 9|
    2 1 5 132 179 10|2 2 5 122 182 10|2 3 5 120 179 10|3 1 1 138 187 11|3 2 1 169 184 11|3 3 1 163 175 11|
    3 1 2 156 176 11|3 2 2 169 190 11|3 3 2 159 175 11"""
    d = pd.DataFrame([[int(v) for v in r.split()] for r in rows.replace("\n", "").split("|")],
                     columns=["trt", "rep", "depth", "damage", "examine", "tpaper"])
    for j in range(1, 12):
        d[f"T{j}"] = (d["tpaper"] == j).astype(int)
    for j in range(1, 4):
        d[f"R{j}"] = (d["rep"] == j).astype(int)
    return d


def _overdis(rng, n=10000):
    x1, x2, x3 = (rng.standard_normal(n) for _ in range(3))
    d = 50 + 5 * (np.arange(n) // 1000)
    p = 1 / (1 + np.exp(-(1 + 0.5 * x1 - 0.75 * x2 + 0.25 * x3)))
    return x1, x2, x3, d, rng.binomial(d, p)


@sim
def overdis() -> pd.DataFrame:
    """overdis.do lines 4-16 and 47-51: grouped binomial outcome y out of d
    trials, and y1 with an x2*x3 interaction in the linear predictor."""
    rng = np.random.default_rng(238947)
    x1, x2, x3, d, y = _overdis(rng)
    x23 = x2 * x3
    p1 = 1 / (1 + np.exp(-(1 + 0.5 * x1 - 0.75 * x2 + 0.25 * x3 + 0.2 * x23)))
    y1 = rng.binomial(d, p1)
    return pd.DataFrame({"x1": x1, "x2": x2, "x3": x3, "d": d, "y": y, "x23": x23, "y1": y1})


@sim
def overdis_mc() -> pd.DataFrame:
    """overdis.do lines 19-42 (GlogitSim): 100 replications of the design."""
    rng = np.random.default_rng(2934288)
    out = []
    for r in range(1, 101):
        x1, x2, x3, d, y = _overdis(rng)
        out.append(pd.DataFrame({"rep": r, "x1": x1, "x2": x2, "x3": x3, "d": d, "y": y}))
    return pd.concat(out, ignore_index=True)


def _negbin(rng, n=10000):
    x1, x2 = rng.standard_normal(n), rng.standard_normal(n)
    nby = rng.poisson(rng.gamma(1 / 0.5, 0.5, n) * np.exp(0.75 * x1 - 1.25 * x2 + 2))
    return x1, x2, nby


@sim
def negbin() -> pd.DataFrame:
    """negbin.do lines 15-22: negative binomial (alpha = 0.5) counts."""
    x1, x2, nby = _negbin(np.random.default_rng(4321))
    return pd.DataFrame({"x1": x1, "x2": x2, "nby": nby})


@sim
def negbin_mc() -> pd.DataFrame:
    """negbin.do lines 24-39 (NegbinSim): 100 replications of the design."""
    rng = np.random.default_rng(43210)
    out = []
    for r in range(1, 101):
        x1, x2, nby = _negbin(rng)
        out.append(pd.DataFrame({"rep": r, "x1": x1, "x2": x2, "nby": nby}))
    return pd.concat(out, ignore_index=True)


@sim
def ztp() -> pd.DataFrame:
    """alternate.do lines 20-27: Poisson counts, log mu = -1 + 0.5 x1 + 1.5 x2."""
    rng = np.random.default_rng(2349)
    n = 50000
    x1, x2 = rng.standard_normal(n), rng.standard_normal(n)
    return pd.DataFrame({"x1": x1, "x2": x2, "yp": rng.poisson(np.exp(-1 + 0.5 * x1 + 1.5 * x2))})


def _zt_poisson(rng, mu):
    """Zero-truncated Poisson draws: redraw the zeros until none is left."""
    y = rng.poisson(mu)
    while (y == 0).any():
        z = y == 0
        y[z] = rng.poisson(mu[z])
    return y


@sim
def zip_sim() -> pd.DataFrame:
    """alternate.do lines 40-48: zero-inflated Poisson yz (Pr(always zero) =
    1 - p, logit(p) = -(0.2 + 0.9 x1 + 0.1 x2))."""
    rng = np.random.default_rng(1234)
    n = 50000
    x1, x2 = rng.standard_normal(n), rng.standard_normal(n)
    yp = rng.poisson(np.exp(2.0 + 0.75 * x1 - 1.25 * x2))
    p = 1 / (1 + np.exp(0.2 + 0.9 * x1 + 0.1 * x2))
    yb = (rng.uniform(size=n) < p).astype(int)
    return pd.DataFrame({"x1": x1, "x2": x2, "yz": yb * yp})


@sim
def zip_small() -> pd.DataFrame:
    """alternate.do lines 62-69: 1,000 zero-inflated Poisson counts with
    binary covariates; the inflation depends on x1 and x3."""
    rng = np.random.default_rng(2323423)
    n = 1000
    x1, x2, x3 = ((rng.uniform(size=n) < 0.5).astype(int) for _ in range(3))
    yc = rng.poisson(np.exp(1 + x1 - x2))
    yz = rng.binomial(1, 1 / (1 + np.exp(1 + x1 - x3)))
    return pd.DataFrame({"x1": x1, "x2": x2, "x3": x3, "y": yc * (yz != 0)})


@sim
def hurdle() -> pd.DataFrame:
    """alternate.do lines 128-147 and 182-201: Poisson-logit hurdle outcomes;
    yz with the hurdle on x1, x2 and yh with the hurdle on z1, z2."""
    rng = np.random.default_rng(1234)
    n = 50000
    x1, x2 = rng.standard_normal(n), rng.standard_normal(n)
    z1 = (rng.uniform(size=n) < 0.2).astype(int)
    z2 = (rng.uniform(size=n) < 0.4).astype(int)
    yp = _zt_poisson(rng, np.exp(2.0 + 0.75 * x1 - 1.25 * x2))
    p = 1 / (1 + np.exp(0.2 + 0.9 * x1 + 0.1 * x2))
    yz = (rng.uniform(size=n) < p).astype(int) * yp
    ph = 1 / (1 + np.exp(-1.0 + 0.9 * z1 + 0.1 * z2))
    yh = (rng.uniform(size=n) < ph).astype(int) * yp
    return pd.DataFrame({"x1": x1, "x2": x2, "z1": z1, "z2": z2, "yz": yz, "yzero": (yz == 0).astype(int),
                         "yh": yh, "yhzero": (yh == 0).astype(int)})


@sim
def nbp() -> pd.DataFrame:
    """alternate.do lines 207-217: NB1 counts ynb1 and NB2 counts ynb2 (alpha 0.25)."""
    rng = np.random.default_rng(2942)
    n = 50000
    x1, x2 = rng.standard_normal(n), rng.standard_normal(n)
    expxb1 = np.exp(1.0 - 1.0 * x1 + 1.25 * x2)
    ap1 = 0.33 * expxb1
    expxb2 = np.exp(1.0 + 1.0 * x1 + 1.0 * x2)
    ap2 = 0.25
    ynb1 = rng.poisson(rng.gamma(ap1, 1 / ap1) * expxb1)
    ynb2 = rng.poisson(rng.gamma(1 / ap2, ap2, n) * expxb2)
    return pd.DataFrame({"x1": x1, "x2": x2, "ynb1": ynb1, "ynb2": ynb2})


@sim
def fmm_nb() -> pd.DataFrame:
    """alternate.do lines 407-424: a three-component mixture of NB2 counts."""
    rng = np.random.default_rng(2342)
    n = 75000
    n1, n2 = rng.standard_normal(n), rng.standard_normal(n)
    b1 = (rng.uniform(size=n) < 0.4).astype(int)
    b2 = (rng.uniform(size=n) < 0.6).astype(int)
    e1 = np.exp(2.0 + 1.5 * n1 - 0.5 * n2 + 3.0 * b1 - 4.0 * b2)
    e2 = np.exp(1.0 + 1.0 * n1 + 1.0 * b1 - 2.0 * b2)
    e3 = np.exp(1.0 - 1.0 * n1 + 1.25 * n2)
    y1 = rng.poisson(rng.gamma(1 / 0.66, 0.66, n) * e1)
    y2 = rng.poisson(rng.gamma(1 / 0.25, 0.25, n) * e2)
    y3 = rng.poisson(rng.gamma(1 / 0.33, 0.33, n) * e3)
    mix = rng.uniform(size=n)
    y = (mix > 0.40) * y1 + (mix < 0.25) * y2 + ((mix > 0.25) & (mix < 0.40)) * y3
    return pd.DataFrame({"n1": n1, "n2": n2, "b1": b1, "b2": b2, "yfmm": y})


@sim
def heap() -> pd.DataFrame:
    """alternate.do lines 434-442: counts heaped at multiples of 3."""
    rng = np.random.default_rng(29342)
    n = 1000
    x1 = (rng.uniform(size=n) < 0.5).astype(int)
    x2 = (rng.uniform(size=n) < 0.5).astype(int)
    p = np.exp(-x1 + 2 * x2) / (1 + np.exp(-x1 + 2 * x2))
    y1 = rng.poisson(np.exp(1 + x1 + 2 * x2))
    y2 = 3 * rng.poisson(np.exp(1 + x1 + 2 * x2 - np.log(3)))
    y = np.where(rng.uniform(size=n) < p, y2, y1)
    return pd.DataFrame({"x1": x1, "x2": x2, "y": y})


@sim
def ordered() -> pd.DataFrame:
    """ordered.do lines 4-9: a four-category outcome cut from a normal latent variable."""
    rng = np.random.default_rng(12345)
    n = 100
    x1 = 3 * rng.uniform(size=n) + 1
    x2 = 2 * rng.uniform(size=n) - 1
    y = 1 + 0.5 * x1 + 1.2 * x2 + rng.standard_normal(n)
    ys = np.where(y <= 2.5, 1, np.where(y <= 3, 2, np.where(y <= 4, 3, 4)))
    return pd.DataFrame({"x1": x1, "x2": x2, "ys": ys})


@sim
def mlogit_frailty() -> pd.DataFrame:
    """cluster.do lines 21-37: a three-category outcome, four replicates per
    id sharing a gamma(1, 1) frailty."""
    rng = np.random.default_rng(2394)
    n = 2000
    idx = np.arange(n) // 4 + 1
    rep = np.arange(n) % 4 + 1
    x1 = (rng.uniform(size=n) < 0.5).astype(int)
    x2 = (rng.uniform(size=n) < 0.5).astype(int)
    lnui = np.repeat(np.log(rng.gamma(1.0, 1.0, n // 4)), 4)
    xb2 = np.exp(1 - 0.5 * x1 - 0.5 * x2 + lnui)
    xb3 = np.exp(1 + x1 - x2 + lnui)
    tot = 1 + xb2 + xb3
    p1, p2 = 1 / tot, xb2 / tot
    u = rng.uniform(size=n)
    y = 1 + (u >= p1).astype(int) + (u >= p1 + p2).astype(int)
    return pd.DataFrame({"id": idx, "rep": rep, "x1": x1, "x2": x2, "y": y})


@sim
def meas_error() -> pd.DataFrame:
    """cluster.do lines 45-58: a linear model whose x3 and x4 are observed
    with error, twice each (a1, a2 and b1, b2)."""
    rng = np.random.default_rng(1239)
    n = 500
    x1 = 10 * rng.uniform(size=n)
    x2 = 5 * rng.uniform(size=n)
    x3, x4 = rng.uniform(size=n), rng.uniform(size=n)
    y = x1 + 2 * x2 + 3 * x3 + 4 * x4 + 5 + rng.standard_normal(n)
    a1, a2 = x3 + 0.25 * rng.standard_normal(n), x3 + 0.25 * rng.standard_normal(n)
    b1, b2 = x4 + 0.25 * rng.standard_normal(n), x4 + 0.25 * rng.standard_normal(n)
    return pd.DataFrame({"x1": x1, "x2": x2, "x3": x3, "x4": x4, "y": y,
                         "a1": a1, "a2": a2, "b1": b1, "b2": b2})


@sim
def frank_poisson() -> pd.DataFrame:
    """bivariate.do lines 76-83: two Poisson counts joined by a Frank copula
    with theta = 12. The book draws them with its rejectsample command (not
    distributed with the code); here the copula is sampled directly (u, then
    v given u by inversion) and each margin is the Poisson quantile."""
    from scipy import stats

    rng = np.random.default_rng(29348)
    n = 1000
    x11, x12, x21, x22 = (rng.binomial(1, 0.5, n) for _ in range(4))
    mu1 = np.exp(1 - x11 + x12)
    mu2 = np.exp(1 + x21 - x22)
    theta = 12.0
    u, w = rng.uniform(size=n), rng.uniform(size=n)
    a = np.exp(-theta * u)
    v = -np.log1p(w * np.expm1(-theta) / (w + (1 - w) * a)) / theta
    y1 = stats.poisson.ppf(u, mu1).astype(int)
    y2 = stats.poisson.ppf(v, mu2).astype(int)
    return pd.DataFrame({"x11": x11, "x12": x12, "x21": x21, "x22": x22, "y1": y1, "y2": y2})


def _design4(n):
    k = np.arange(n) % 4
    return ((k == 1) | (k == 3)).astype(int), ((k == 2) | (k == 3)).astype(int)


@sim
def syn_gauss() -> pd.DataFrame:
    """syn.do lines 37-52: Gaussian outcomes, identity link; ys is yp's
    companion draw standardized within each cell to the cell's mean."""
    rng = np.random.default_rng(2393)
    x1, x2 = _design4(10000)
    eta = 1.0 + x1 + x2
    yp = rng.normal(eta)
    ys = rng.normal(eta)
    for a in (0, 1):
        for b in (0, 1):
            m = (x1 == a) & (x2 == b)
            ys[m] = (ys[m] - ys[m].mean()) / ys[m].std(ddof=1) + eta[m]
    return pd.DataFrame({"x1": x1, "x2": x2, "yp": yp, "ys": ys})


def _binary(seed, n, b0, b1, inv):
    rng = np.random.default_rng(seed)
    x1 = (np.arange(n) % 2 == 1).astype(int)
    mu = inv(b0 + b1 * x1)
    return pd.DataFrame({"x1": x1, "yp": (rng.uniform(size=n) < mu).astype(int)})


@sim
def syn_logit() -> pd.DataFrame:
    """syn.do lines 73-78: binary outcome, logit link, eta = 1 + x1."""
    return _binary(8721, 10000, 1.0, 1.0, lambda e: 1 / (1 + np.exp(-e)))


@sim
def syn_probit() -> pd.DataFrame:
    """syn.do lines 114-119: binary outcome, probit link, eta = 1 - 1.5 x1."""
    from scipy import stats

    return _binary(23224, 50000, 1.0, -1.5, stats.norm.cdf)


@sim
def syn_cloglog() -> pd.DataFrame:
    """syn.do lines 139-144: binary outcome, cloglog link, eta = 0.5 - 0.5 x1."""
    return _binary(82344, 50000, 0.5, -0.5, lambda e: 1 - np.exp(-np.exp(e)))


@sim
def syn_loglink() -> pd.DataFrame:
    """syn.do lines 159-166: Gaussian outcome with log link (sd 2) and its log
    (seed 23930; the book reuses 2393, the seed of syn_gauss)."""
    rng = np.random.default_rng(23930)
    x1, x2 = _design4(10000)
    y = rng.normal(np.exp(1.0 + x1), 2.0)
    with np.errstate(invalid="ignore"):
        ly = np.log(np.where(y > 0, y, np.nan))
    return pd.DataFrame({"x1": x1, "x2": x2, "y": y, "ly": ly})


def data(name: str) -> pd.DataFrame:
    return SIMS[name]()


def write_csv() -> None:
    out = CACHE / "sim"
    out.mkdir(parents=True, exist_ok=True)
    for name, f in SIMS.items():
        f().to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    write_csv()
    print(f"{len(SIMS)} simulated data sets in {CACHE / 'sim'}")
