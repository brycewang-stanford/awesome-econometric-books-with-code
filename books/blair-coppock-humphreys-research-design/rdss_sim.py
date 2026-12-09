"""Simulated data for the design declarations of Blair, Coppock and Humphreys.

The book declares each design in R's DeclareDesign and diagnoses it by
simulating it many times. R's random numbers cannot be reproduced in Python,
so this module draws the simulations once with NumPy (fixed seeds) and writes
them to ``<RDSS_CACHE>/sim/<key>.csv`` with a ``sim`` column; StatsPAI
estimates on these data frames and the Stata reference run reads the same
files. The diagnosands therefore differ from the book's printed ones by
Monte Carlo error only, and StatsPAI and Stata see identical data.

Two parts:

* NumPy versions of the randomizr / fabricatr functions the declarations
  use (``complete_ra``, ``block_ra``, ``cluster_ra``,
  ``block_and_cluster_ra``, ``complete_rs``, ``simple_rs``, ``strata_rs``,
  ``cluster_rs``, ``strata_and_cluster_rs``, ``cut_equal``, ``scale``);
* one ``draw_<id>(rng, ...)`` function per declaration, returning one
  simulated data set with its inquiries in columns named ``inq_*``.

``simulate(key, draw, S)`` stacks S draws (seed from the key) and writes the
CSV that the do-files read.
"""

from __future__ import annotations

import os
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

CACHE = Path(os.environ.get("RDSS_CACHE") or Path.home() / ".cache" / "rdss-data")
SIMDIR = CACHE / "sim"


# ---------------------------------------------------------------- randomizr

def _n_from_prob(rng, N, prob):
    """randomizr's rule: floor(N * prob) plus one more with the remainder's probability."""
    m = int(np.floor(N * prob + 1e-12))
    return m + int(rng.random() < N * prob - m)


def complete_ra(rng, N, prob=0.5, m=None):
    """Exactly m (or about N * prob) of N units treated (1), the rest 0."""
    if m is None:
        m = _n_from_prob(rng, N, prob)
    z = np.zeros(N)
    z[rng.choice(N, size=m, replace=False)] = 1
    return z


def complete_ra_multi(rng, N, prob_each):
    """Multi-arm complete random assignment: arm codes 0..k-1."""
    prob_each = np.asarray(prob_each, float)
    m = np.floor(N * prob_each).astype(int)
    rest = N - m.sum()
    if rest > 0:
        extra = rng.choice(len(m), size=rest, replace=False, p=(N * prob_each - m) / (N * prob_each - m).sum())
        m[extra] += 1
    z = np.repeat(np.arange(len(m)), m)
    return rng.permutation(z)


def block_ra(rng, blocks, prob=0.5, block_prob=None, prob_unit=None, block_m=None):
    """Complete random assignment within each block (blocks in sorted order)."""
    blocks = np.asarray(blocks)
    z = np.zeros(len(blocks))
    for j, b in enumerate(np.unique(blocks)):
        idx = np.flatnonzero(blocks == b)
        if block_m is not None:
            z[idx] = complete_ra(rng, len(idx), m=block_m[j])
        else:
            p = prob if block_prob is None else block_prob[j]
            if prob_unit is not None:
                p = np.asarray(prob_unit)[idx][0]
            z[idx] = complete_ra(rng, len(idx), p)
    return z


def cluster_ra(rng, clusters, prob=0.5, prob_each=None):
    """Whole clusters assigned by complete random assignment."""
    clusters = np.asarray(clusters)
    u, inv = np.unique(clusters, return_inverse=True)
    zc = complete_ra(rng, len(u), prob) if prob_each is None else complete_ra_multi(rng, len(u), prob_each)
    return zc[inv]


def block_and_cluster_ra(rng, blocks, clusters, block_m=None, prob=0.5):
    """Clusters assigned by complete random assignment within each block."""
    blocks, clusters = np.asarray(blocks), np.asarray(clusters)
    z = np.zeros(len(blocks))
    for j, b in enumerate(np.unique(blocks)):
        idx = np.flatnonzero(blocks == b)
        u, inv = np.unique(clusters[idx], return_inverse=True)
        zc = complete_ra(rng, len(u), prob, m=None if block_m is None else block_m[j])
        z[idx] = zc[inv]
    return z


def complete_rs(rng, N, n):
    s = np.zeros(N, bool)
    s[rng.choice(N, size=n, replace=False)] = True
    return s


def simple_rs(rng, N, prob):
    return rng.random(N) < prob


def strata_rs(rng, strata, n=None, prob=None, strata_n=None):
    strata = np.asarray(strata)
    s = np.zeros(len(strata), bool)
    for j, b in enumerate(np.unique(strata)):
        idx = np.flatnonzero(strata == b)
        k = n if n is not None else (strata_n[j] if strata_n is not None else _n_from_prob(rng, len(idx), prob))
        s[rng.choice(idx, size=k, replace=False)] = True
    return s


def cluster_rs(rng, clusters, n):
    u, inv = np.unique(np.asarray(clusters), return_inverse=True)
    return complete_rs(rng, len(u), n)[inv]


def strata_and_cluster_rs(rng, strata, clusters, prob):
    strata, clusters = np.asarray(strata), np.asarray(clusters)
    s = np.zeros(len(strata), bool)
    for b in np.unique(strata):
        idx = np.flatnonzero(strata == b)
        u, inv = np.unique(clusters[idx], return_inverse=True)
        s[idx] = complete_rs(rng, len(u), _n_from_prob(rng, len(u), prob))[inv]
    return s


def cut_equal(x, k):
    """R's ``as.numeric(cut(x, k))``: k equal-width bins over the range widened by 0.1%."""
    x = np.asarray(x, float)
    lo, hi = x.min(), x.max()
    d = (hi - lo) / 1000
    br = np.linspace(lo, hi, k + 1)
    br[0], br[-1] = lo - d, hi + d
    return np.searchsorted(br, x, side="left").clip(1, k).astype(float)


def scale(x):
    """R's ``scale()``: centred and divided by the sample s.d. (n - 1)."""
    x = np.asarray(x, float)
    return (x - x.mean()) / x.std(ddof=1)


# ---------------------------------------------------------------- stacking

def simulate(key, draw, S, seed=None, **kw) -> pd.DataFrame:
    """S draws of ``draw(rng, **kw)`` stacked with a ``sim`` column, also written to the cache."""
    rng = np.random.default_rng(zlib.crc32(key.encode()) if seed is None else seed)
    out = []
    for s in range(S):
        d = draw(rng, **kw)
        d.insert(0, "sim", s + 1)
        out.append(d)
    df = pd.concat(out, ignore_index=True)
    SIMDIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(SIMDIR / f"{key}.csv", index=False, float_format="%.17g")
    return df


def po(Z, y0, y1):
    """reveal_outcomes for a binary treatment."""
    return np.where(np.asarray(Z) == 1, y1, y0)


# ---------------------------------------------------------------- declarations

def draw_2_1(rng, b=0.0, n=150, blocked=False):
    """Declarations 2.1 / 2.2: population of 1,000, sample, (block) assignment."""
    N = 1000
    history = rng.integers(0, 2, N).astype(float)
    e0, tau, e1 = rng.normal(size=N), rng.uniform(0, 0.5), rng.normal(size=N)
    y0, y1 = b * history + e0, b * history + tau + e1
    ate = np.mean(y1 - y0)
    s = complete_rs(rng, N, n)
    h, y0, y1 = history[s], y0[s], y1[s]
    Z = block_ra(rng, h) if blocked else complete_ra(rng, n)
    return pd.DataFrame({"history": h, "Z": Z, "Y": po(Z, y0, y1), "inq": ate})


def draw_4_1(rng):
    N = 100
    U = rng.normal(size=N)
    y0, y1 = U, 0.25 + U
    pate = np.mean(y1 - y0)
    s = complete_rs(rng, N, 50)
    Z = complete_ra(rng, 50)
    return pd.DataFrame({"Z": Z, "Y": po(Z, y0[s], y1[s]), "inq": pate})


def draw_5_1(rng):
    N = 1000
    U = rng.normal(size=N)
    X = (rng.random(N) < norm.cdf(U)).astype(float)
    Y = (rng.random(N) < norm.cdf(U + X)).astype(float)
    inq = Y[X == 1].mean()
    s = simple_rs(rng, N, 0.1)
    return pd.DataFrame({"X": X[s], "Y": Y[s], "inq": inq})


def draw_7_1(rng):
    Y = 1 + rng.normal(size=20)
    s = complete_rs(rng, 20, 10)
    return pd.DataFrame({"Y": Y, "S": s.astype(float)})


def draw_9_1(rng, true_mean=None):
    N = 100
    age = (rng.integers(0, 81, N) if true_mean is None else np.round(rng.normal(true_mean, 23, N))).astype(float)
    inq = age.mean()
    s = complete_rs(rng, N, 3)
    return pd.DataFrame({"age": age[s], "inq": inq})


def draw_9_6(rng, blocked):
    N = 100
    X = (rng.random(N) < 0.5).astype(float)
    U = rng.normal(size=N)
    y0, y1 = -0.5 * X + U, 0.5 - 0.5 * X + 0.5 * X + U
    Z = block_ra(rng, X, block_prob=[0.1, 0.8]) if blocked else complete_ra(rng, N)
    p = np.where(X == 0, 0.1, 0.8)
    probs = np.where(Z == 1, p, 1 - p)     # obtain_condition_probabilities with the block probabilities
    return pd.DataFrame({"X": X, "Z": Z, "Y": po(Z, y0, y1), "ipw": 1 / probs, "inq": np.mean(y1 - y0)})


def draw_9_7(rng, foos, block_m=(71, 47, 60, 48, 35, 39, 63, 32, 52)):
    """One assignment of streets within wards (Foos et al.) and its inverse probability weights."""
    ward, street = foos["ward"].to_numpy(), foos["street"].to_numpy()
    Z = block_and_cluster_ra(rng, ward, street, block_m=block_m)
    nstreet = foos.groupby("ward")["street"].nunique()
    p = np.array([block_m[sorted(nstreet.index).index(w)] / nstreet[w] for w in ward])
    probs = np.where(Z == 1, p, 1 - p)
    return Z, 1 / probs


def draw_10_1(rng, N=100, tau=0.2, runif_tau=False, prob=0.5):
    U = rng.normal(size=N)
    t = rng.uniform(0, 0.5) if runif_tau else tau
    y0, y1 = U, t + U
    Z = complete_ra(rng, N, prob)
    return pd.DataFrame({"Z": Z, "Y": po(Z, y0, y1), "inq": np.mean(y1 - y0)})


def draw_10_3(rng, tau1, tau2):
    N = 200
    U = rng.normal(size=N)
    Z = complete_ra(rng, N)
    return pd.DataFrame({"Z": Z, "Y1": tau1 * Z + U, "Y2": tau2 * Z + U, "inq1": tau1, "inq2": tau2})


def draw_10_4(rng, effect_size=0.1):
    N = 100
    U, X = rng.normal(size=N), rng.normal(size=N)
    y0, y1 = X + U, effect_size + X + U
    Z = complete_ra(rng, N)
    return pd.DataFrame({"X": X, "Z": Z, "Y": po(Z, y0, y1), "inq": effect_size})


def draw_10a(rng, het, prob):
    N = 100
    y0 = rng.normal(0, 1 - het, N)
    y1 = rng.normal(1, 1 + het, N)
    Z = complete_ra(rng, N, prob)
    return pd.DataFrame({"Z": Z, "Y": po(Z, y0, y1), "inq": np.mean(y1 - y0)})


def draw_11_1(rng):
    return pd.DataFrame({"Y": (rng.random(100) < 0.55).astype(float)})


def dip(x):
    return (x <= 1) * x + (x > 1) * (x - 2) ** 2 + 0.2


X_RANGE = np.linspace(0, 3, 50)


def draw_11_4(rng):
    """100 data rows (grid = 0) and the 50 points of x_range (grid = 1, Y missing, inq = dip(X))."""
    X = rng.uniform(0, 3, 100)
    d = pd.DataFrame({"X": X, "Y": dip(X) + rng.normal(0, 0.5, 100), "grid": 0, "inq": np.nan})
    g = pd.DataFrame({"X": X_RANGE, "Y": np.nan, "grid": 1, "inq": dip(X_RANGE)})
    return pd.concat([d, g], ignore_index=True)


def draw_11_5(rng):
    N = 10
    y0 = (rng.random(N) < 0.6).astype(float)
    y1 = (rng.random(N) < 0.8).astype(float)
    Z = complete_ra(rng, N)
    return pd.DataFrame({"Z": Z, "Y": po(Z, y0, y1), "inq": np.mean(y1 - y0)})


def draw_13_2(rng):
    N = 1000
    U = rng.normal(size=N)
    X = U + rng.normal(0, 0.5, N)
    y0, y1 = U, 0.2 + U
    inq = np.mean(y1 - y0)
    s = simple_rs(rng, N, 0.2)
    X, y0, y1 = X[s], y0[s], y1[s]
    Z = complete_ra(rng, len(X))
    return pd.DataFrame({"X": X, "Z": Z, "Y": po(Z, y0, y1), "inq": inq})


def draw_12_1(rng):
    """Italian villages: 660 x 100 citizens; 192 villages x 48 sampled; three arms by village."""
    nv, nc = 660, 100
    village = np.repeat(np.arange(1, nv + 1), nc)
    u_v = np.repeat(rng.normal(0, 0.1, nv), nc)
    u_c = rng.normal(size=nv * nc)
    lat = {k: norm.cdf(u_c + u_v + a) for k, a in [(0, 0.0), (1, 0.10), (2, 0.15)]}
    inq_p, inq_s = np.mean(lat[1] - lat[0]), np.mean(lat[2] - lat[0])
    sv = cluster_rs(rng, village, 192)
    idx = np.flatnonzero(sv)
    sc = strata_rs(rng, village[idx], n=48)
    idx = idx[sc]
    Z = cluster_ra(rng, village[idx], prob_each=[0.25, 0.375, 0.375])
    ylat = np.choose(Z.astype(int), [lat[0][idx], lat[1][idx], lat[2][idx]])
    yobs = (rng.random(len(idx)) < ylat).astype(float)
    return pd.DataFrame({"villages": village[idx], "Z": Z, "Y": yobs, "inq_p": inq_p, "inq_s": inq_s})


def portola(seed=343):
    rng = np.random.default_rng(seed)
    ystar = rng.normal(size=2100)
    return pd.DataFrame({"Y_star": ystar, "Y": cut_equal(ystar, 7)})


def draw_15_1(rng, pop, effort=None):
    s = complete_rs(rng, len(pop), 100)
    d = pop.loc[s].reset_index(drop=True)
    d["inq"] = pop["Y"].mean()
    if effort is not None:
        d["R"] = (rng.random(len(d)) < norm.cdf(d["Y_star"] + effort)).astype(float)
        d.loc[d["R"] == 0, "Y"] = np.nan
    return d.drop(columns="Y_star")


def nigeria(seed=4415, icc=0.4):
    rng = np.random.default_rng(seed)
    state = np.repeat([1, 2], 500 * 100)
    loc_mean = np.repeat([-0.2, 0.2], 500)
    loc_shock = rng.normal(loc_mean, np.sqrt(icc))
    locality = np.repeat(np.arange(1, 1001), 100)
    ystar = np.repeat(loc_shock, 100) + rng.normal(0, np.sqrt(1 - icc), 100_000)
    return pd.DataFrame({"state": state, "locality": locality, "Y": cut_equal(ystar, 7)})


def budget_function(cluster_prob):
    budget, cluster_cost, individual_cost, n_clusters, n_ind = 20000, 20, 2, 1000, 100
    remaining = budget - cluster_prob * n_clusters * cluster_cost
    sampleable = cluster_prob * n_clusters * n_ind
    return min((remaining / individual_cost) / sampleable, 1)


def draw_15_3(rng, pop, cluster_prob=0.5):
    s = strata_and_cluster_rs(rng, pop["state"], pop["locality"], cluster_prob)
    d = pop.loc[s].reset_index(drop=True)
    s2 = strata_rs(rng, d["locality"], prob=budget_function(cluster_prob))
    d = d.loc[s2].reset_index(drop=True)
    d["inq"] = pop["Y"].mean()
    return d


# R's datasets::state.x77 (U.S. Department of Commerce, Statistical Abstract of
# the United States, 1977): state, population (thousands, 1975), percent high
# school graduates (1970). Only these two columns are used (Declaration 15.4).
STATE_X77 = [
    ('Alabama', 3615, 41.3),
    ('Alaska', 365, 66.7),
    ('Arizona', 2212, 58.1),
    ('Arkansas', 2110, 39.9),
    ('California', 21198, 62.6),
    ('Colorado', 2541, 63.9),
    ('Connecticut', 3100, 56),
    ('Delaware', 579, 54.6),
    ('Florida', 8277, 52.6),
    ('Georgia', 4931, 40.6),
    ('Hawaii', 868, 61.9),
    ('Idaho', 813, 59.5),
    ('Illinois', 11197, 52.6),
    ('Indiana', 5313, 52.9),
    ('Iowa', 2861, 59),
    ('Kansas', 2280, 59.9),
    ('Kentucky', 3387, 38.5),
    ('Louisiana', 3806, 42.2),
    ('Maine', 1058, 54.7),
    ('Maryland', 4122, 52.3),
    ('Massachusetts', 5814, 58.5),
    ('Michigan', 9111, 52.8),
    ('Minnesota', 3921, 57.6),
    ('Mississippi', 2341, 41),
    ('Missouri', 4767, 48.8),
    ('Montana', 746, 59.2),
    ('Nebraska', 1544, 59.3),
    ('Nevada', 590, 65.2),
    ('New Hampshire', 812, 57.6),
    ('New Jersey', 7333, 52.5),
    ('New Mexico', 1144, 55.2),
    ('New York', 18076, 52.7),
    ('North Carolina', 5441, 38.5),
    ('North Dakota', 637, 50.3),
    ('Ohio', 10735, 53.2),
    ('Oklahoma', 2715, 51.6),
    ('Oregon', 2284, 60),
    ('Pennsylvania', 11860, 50.2),
    ('Rhode Island', 931, 46.4),
    ('South Carolina', 2816, 37.8),
    ('South Dakota', 681, 53.3),
    ('Tennessee', 4173, 41.8),
    ('Texas', 12237, 47.4),
    ('Utah', 1203, 67.3),
    ('Vermont', 472, 57.1),
    ('Virginia', 4981, 47.8),
    ('Washington', 3559, 63.5),
    ('West Virginia', 1799, 41.6),
    ('Wisconsin', 4589, 54.5),
    ('Wyoming', 376, 62.9),
]


def states_15_4(seed=154):
    """The book's ``states`` table: drawn once, so state shocks and inquiries are fixed across simulations."""
    rng = np.random.default_rng(seed)
    st = pd.DataFrame(STATE_X77, columns=["state", "population", "hs_grad"])
    st["state_n"] = np.round(st.population / st.population.sum() * 1998.6).astype(int)
    st["prob_HS"] = st.hs_grad / 100
    st["state_shock"] = rng.normal(0, 0.5, len(st))
    st["state_mean"] = st.prob_HS * norm.cdf(0.2 + st.state_shock) + (1 - st.prob_HS) * norm.cdf(st.state_shock)
    return st[["state", "state_n", "prob_HS", "state_shock", "state_mean"]]


def draw_15_4(rng, states):
    """MRP: individuals by state (state.x77 population shares), HS, policy support."""
    st = states.copy()
    d = st.loc[st.index.repeat(st.state_n)].reset_index(drop=True)
    N = len(d)
    d["HS"] = (rng.random(N) < d.prob_HS).astype(float)
    d["PS_weight"] = np.where(d.HS == 0, 1 - d.prob_HS, d.prob_HS)
    shock = rng.normal(0, 0.5, N)
    d["policy_support"] = (rng.random(N) < norm.cdf(0.2 * d.HS + shock + d.state_shock)).astype(float)
    d["state_id"] = d["state"].map({s: i + 1 for i, s in enumerate(st["state"])})
    return d


def draw_15_6(rng):
    N = 500
    X = np.tile([0.0, 1.0], N // 2)
    ystar = 1 + X + 2 * rng.normal(size=N)
    inq = scale(ystar)[X == 1].mean()
    Y1 = 3 + 0.1 * ystar + rng.normal(0, 5, N)
    Y2 = 2 + 1.0 * ystar + rng.normal(0, 2, N)
    Y3 = 1 + 0.5 * ystar + rng.normal(0, 1, N)
    avg = (scale(Y1) + scale(Y2) + scale(Y3)) / 3

    def zc(y):
        return (y - y[X == 0].mean()) / y[X == 0].std(ddof=1)

    adj = (zc(Y1) + zc(Y2) + zc(Y3)) / 3
    resc = scale(scale(Y1) + scale(Y2) + scale(Y3))
    # princomp(~ Y_1 + Y_2 + Y_2, cor = TRUE)$scores[, 1]: the book's formula repeats Y_2
    M = np.column_stack([Y1, Y2, Y2])
    Zs = (M - M.mean(0)) / M.std(0, ddof=0)
    w, v = np.linalg.eigh(np.corrcoef(M, rowvar=False))
    v1 = v[:, np.argmax(w)]
    v1 = v1 if v1[1] >= 0 else -v1
    ff = Zs @ v1
    return pd.DataFrame({"X": X, "Y_avg": avg, "Y_avg_adjusted": adj, "Y_avg_rescaled": resc,
                         "Y_first_factor": ff, "inq": inq})


def draw_16_2(rng):
    N = 100
    U = rng.normal(size=N)
    X = (rng.random(N) < 0.5).astype(float)
    D = (rng.random(N) < 0.25 + 0.5 * X).astype(float)
    y0 = 0.2 * X + U
    y1 = y0 + 0.5
    att = np.mean((y1 - y0)[D == 1])
    d = pd.DataFrame({"X": X, "D": D, "Y": po(D, y0, y1), "inq": att})
    # MatchIt exact matching, ATT weights: treated 1, controls n_t,s / n_c,s rescaled to sum to the matched controls
    g = d.groupby("X")["D"].agg(["sum", "count"])
    g["nc"] = g["count"] - g["sum"]
    keep = d["X"].map((g["sum"] > 0) & (g["nc"] > 0))
    d = d[keep].reset_index(drop=True)
    w = np.where(d.D == 1, 1.0, d.X.map(g["sum"] / g["nc"]))
    nc, nt = (d.D == 0).sum(), (d.D == 1).sum()
    w = np.where(d.D == 1, 1.0, w * nc / nt)
    d["weights"] = w
    return d


def draw_16_3(rng, n_units=20, n_t=20):
    u_unit = rng.normal(size=n_units)
    d_unit = (u_unit > np.median(u_unit)).astype(float)
    d_time = rng.integers(1, n_t + 1, n_units)
    u_time = rng.normal(size=n_t)
    units = np.repeat(np.arange(1, n_units + 1), n_t)
    periods = np.tile(np.arange(1, n_t + 1), n_units)
    U = rng.normal(size=n_units * n_t)
    base = U + u_unit[units - 1] + u_time[periods - 1]
    dt = d_time[units - 1]
    y0 = base
    y1 = base + (0.2 - 1 * (dt - periods))
    D = ((d_unit[units - 1] == 1) & (periods >= dt)).astype(float)
    d = pd.DataFrame({"units": units, "periods": periods, "D": D, "Y": po(D, y0, y1)})
    d["D_lag"] = d.groupby("units")["D"].shift(1)
    att = np.mean((y1 - y0)[D == 1]) if D.sum() else np.nan
    sw = (D == 1) & (d["D_lag"].to_numpy() == 0)
    d["inq_att"] = att
    d["inq_sw"] = np.mean((y1 - y0)[sw]) if sw.sum() else np.nan
    return d


def draw_16_4(rng):
    N = 100
    U = rng.normal(size=N)
    d0, d1 = (U > 0).astype(float), (1 + U > 0).astype(float)
    complier = (d1 == 1) & (d0 == 0)
    Z = complete_ra(rng, N)
    D = po(Z, d0, d1)
    Y = 0.1 * D + 0.25 + U
    return pd.DataFrame({"Z": Z, "D": D, "Y": Y, "inq": 0.1 if complier.any() else np.nan})


CUT = 0.5


def _rd_control(x):
    x = x - CUT
    return 0.7 * x - 0.8 * x ** 2 + 0.5 * x ** 3 + 1 * x ** 4


def _rd_treat(x):
    x = x - CUT
    return 0 * x - 1.5 * x ** 2 + 0.5 * x ** 3 + 0.8 * x ** 4 + 0.15


def draw_16_5(rng):
    N = 500
    U = rng.normal(0, 0.1, N)
    X = rng.uniform(0, 1, N) + U
    D = (X > CUT).astype(float)
    Y = po(D, _rd_control(X) + U, _rd_treat(X) + U)
    return pd.DataFrame({"X": X, "D": D, "Y": Y, "X_c": X - CUT, "inq": _rd_treat(CUT) - _rd_control(CUT)})


def draw_17_1(rng):
    """Audit experiment; the book's code compares "Never-Responder" with "Never-responder" (see README)."""
    N = 500
    t = rng.choice(3, size=N, p=[0.30, 0.05, 0.65])     # 0 always, 1 anti-Latino, 2 never
    y_white = (t != 2).astype(float)
    y_latino = (t == 0).astype(float)
    Z = complete_ra(rng, N)                              # 1 = white, 0 = latino
    return pd.DataFrame({"Z": Z, "Y": po(Z, y_latino, y_white), "inq": np.mean(t == 1)})


def draw_17_2(rng):
    N = 5000
    t0 = rng.choice(3, size=N, p=[0.30, 0.05, 0.65])
    tau = rng.random(N) < 0.5
    t1 = np.where((t0 == 1) & tau, 0, t0)
    ate = np.mean((t1 == 1).astype(float) - (t0 == 1))
    D = complete_ra(rng, N)
    t = po(D, t0, t1)
    y_white, y_latino = (t != 2).astype(float), (t == 0).astype(float)
    Z = complete_ra(rng, N)
    return pd.DataFrame({"Z": Z, "D": D, "Y": po(Z, y_latino, y_white), "inq": ate})


def draw_17_3(rng):
    N = 500
    cc = rng.binomial(3, 0.5, N)
    ys = rng.binomial(1, 0.3, N)
    Z = complete_ra(rng, N)
    return pd.DataFrame({"Z": Z, "Y_list": ys * Z + cc, "inq": ys.mean()})


def draw_17_4(rng, N=500, proportion_hiding=0.0, direct=True):
    cc = rng.binomial(3, 0.5, N).astype(float)
    ystar = rng.binomial(1, 0.3, N).astype(float)
    W = np.where(ystar == 1, rng.binomial(1, proportion_hiding, N), 0) if direct else np.zeros(N)
    Z = complete_ra(rng, N)
    d = pd.DataFrame({"Z": Z, "Y_list": ystar * Z + cc, "inq": ystar.mean()})
    if direct:
        d["Y_direct"] = ystar - W
    return d


LEVELS = {"gender": ["Man", "Woman"], "party": ["Left", "Right"], "region": ["North", "South", "East", "West"]}


def _cj_assign(rng, n):
    return {a: complete_ra_multi(rng, n, [1 / len(v)] * len(v)) for a, v in LEVELS.items()}


def _cj_utility(g, p, r, u):
    return 0.25 * (g == 1) * np.isin(r, [0, 2]) + 0.5 * (p == 1) * np.isin(r, [0, 1]) + u


def _cj_choice(U):
    U = U.reshape(-1, 2)
    first = (U[:, 0] > U[:, 1]).astype(float)
    return np.column_stack([first, 1 - first]).ravel()


def draw_17_5(rng, n_subjects=500, n_tasks=3):
    n = n_subjects * n_tasks * 2
    subject = np.repeat(np.arange(1, n_subjects + 1), n_tasks * 2)
    u = rng.normal(size=n)
    # inquiries (conjoint_inquiries): AMCE of each level against the reference, other attributes redrawn
    inq = {}
    for a, lv in LEVELS.items():
        for k in range(1, len(lv)):
            A = _cj_assign(rng, n)
            cA, cB = dict(A), dict(A)
            cA[a] = A[a].copy(); cB[a] = A[a].copy()
            cA[a][1::2] = 0; cB[a][1::2] = k
            chA = _cj_choice(_cj_utility(cA["gender"], cA["party"], cA["region"], u))[1::2]
            chB = _cj_choice(_cj_utility(cB["gender"], cB["party"], cB["region"], u))[1::2]
            inq[f"inq_{a}{lv[k]}"] = np.mean(chB - chA)
    A = _cj_assign(rng, n)
    choice = _cj_choice(_cj_utility(A["gender"], A["party"], A["region"], u))
    d = pd.DataFrame({"subject": subject, "gender": A["gender"], "party": A["party"], "region": A["region"],
                      "choice": choice})
    for k, v in inq.items():
        d[k] = v
    return d


def _invested(a1, a2):
    with np.errstate(divide="ignore", invalid="ignore"):
        ua = (1 - a1) * np.log(1 - a1) + a1 * np.log(2 * a1)
        ub = (1 - a1) * np.log(2 * a2) + a1 * np.log(2 * (1 - a2))
    return np.where(ua > ub, a1, 1.0)


def _returned(x1, a2):
    return ((2 * a2 * x1 - (1 - a2) * (1 - x1)) / (2 * x1)) * (x1 > (1 - a2) / (1 + a2))


GRID_I, GRID_R = np.arange(0, 101) / 100, np.arange(1, 101) / 100


def draw_17_6(rng, n_pairs=200):
    N = 2 * n_pairs
    a = rng.uniform(size=N)
    with np.errstate(divide="ignore", invalid="ignore"):
        trusting = np.mean([np.mean(_invested(ai, GRID_I)) for ai in a])
        trustworthy = np.mean([np.mean(_returned(GRID_R, ai)) for ai in a])
    pair = complete_ra_multi(rng, N, [1 / n_pairs] * n_pairs)
    role = 1 + block_ra(rng, pair)
    order = np.lexsort((role, pair))
    a1, a2 = a[order][0::2], a[order][1::2]
    inv = _invested(a1, a2)
    ret = _returned(inv, a2)
    return pd.DataFrame({"invested": inv, "returned": ret, "inq_t": trusting, "inq_w": trustworthy})


def draw_18_2(rng, r_sq=0.0):
    N = 100
    C = np.array([[1, np.sqrt(r_sq)], [np.sqrt(r_sq), 1]])
    UX = rng.multivariate_normal([0, 0], C, size=N)
    U, X = UX[:, 0], UX[:, 1]
    Z = complete_ra(rng, N)
    return pd.DataFrame({"X": X, "Z": Z, "Y": 0.1 * Z + U, "inq": 0.1})


def draw_18_3(rng, prob=0.5, control_slope=-1):
    N = 100
    X = rng.uniform(0, 1, N)
    U = rng.normal(0, 0.1, N)
    y1, y0 = X + U, control_slope * X + U
    Z = complete_ra(rng, N, prob)
    return pd.DataFrame({"X": X, "Z": Z, "Y": po(Z, y0, y1), "inq": np.mean(y1 - y0)})


def draw_18_4(rng):
    N = 500
    X = np.repeat([0.0, 1.0], N // 2)
    U = rng.normal(0, 0.25, N)
    Z = block_ra(rng, X, block_prob=[0.2, 0.5])
    p = np.where(X == 0, 0.2, 0.5)
    probs = np.where(Z == 1, p, 1 - p)
    return pd.DataFrame({"X": X, "Z": Z, "Y": 0.2 * Z + X + U, "ipw": 1 / probs, "inq": 0.2})


def draw_18_5(rng, icc=0.9):
    size = np.tile(np.arange(10, 60, 10), 2)
    cshock = scale(size + rng.normal(0, 5, 10)) * np.sqrt(icc)
    ctau = rng.normal(0, np.sqrt(icc), 10)
    cl = np.repeat(np.arange(1, 11), size)
    n = len(cl)
    ishock, itau = rng.normal(0, np.sqrt(1 - icc), n), rng.normal(0, np.sqrt(1 - icc), n)
    y0 = cshock[cl - 1] + ishock
    y1 = y0 + ctau[cl - 1] + itau
    Z = block_and_cluster_ra(rng, np.repeat(size, size), cl)
    return pd.DataFrame({"cluster": cl, "Z": Z, "Y": po(Z, y0, y1), "inq": np.mean(y1 - y0)})


def fixed_pop_18_6(seed=343):
    rng = np.random.default_rng(seed)
    N = 10000
    X = (rng.random(N) < 0.2).astype(float)
    y0 = (rng.random(N) < 0.7 - 0.4 * X).astype(float)
    y1 = (rng.random(N) < 0.8 - 0.6 * X).astype(float)
    return pd.DataFrame({"X": X, "Y_Z_0": y0, "Y_Z_1": y1})


def draw_18_6(rng, pop):
    X = pop["X"].to_numpy()
    inq = (pop.Y_Z_1 - pop.Y_Z_0)[X == 1].mean() - (pop.Y_Z_1 - pop.Y_Z_0)[X == 0].mean()
    s = strata_rs(rng, X, strata_n=[500, 500])
    d = pop.loc[s].reset_index(drop=True)
    Z = block_ra(rng, d["X"])
    return pd.DataFrame({"X": d.X, "Z": Z, "Y": po(Z, d.Y_Z_0, d.Y_Z_1), "inq": inq})


def draw_18_7(rng, a=0.2, b=0.1, c=0.1):
    N = 1000
    U = rng.normal(size=N)
    Z1 = complete_ra(rng, N)
    Z2 = block_ra(rng, Z1)
    return pd.DataFrame({"Z1": Z1, "Z2": Z2, "Y": a * Z1 + b * Z2 + c * Z1 * Z2 + U,
                         "inq_1": a, "inq_2": a + c, "inq_3": b, "inq_4": b + c, "inq_6": c})


def draw_18_8(rng):
    N = 100
    t = np.repeat([0, 1, 2], [20, 20, 60])              # always-taker, never-taker, complier
    U = rng.normal(size=N)
    base = np.choose(t, [-0.25, 0.75, 0.25]); slope = np.choose(t, [-0.50, -0.25, 0.50])
    d1 = np.isin(t, [0, 2]).astype(float); d0 = (t == 0).astype(float)
    Z = complete_ra(rng, N)
    D = po(Z, d0, d1)
    Y = base + slope * D + U
    return pd.DataFrame({"Z": Z, "D": D, "Y": Y, "inq_ate": slope.mean(), "inq_cace": 0.5})


def draw_18_9(rng, compliance_rate=0.2, placebo=False):
    N = 400
    comp = rng.random(N) < compliance_rate
    U = rng.normal(size=N)
    base, slope = np.where(comp, 0.25, 0.75), np.where(comp, 0.50, -0.25)
    if placebo:
        s = complete_rs(rng, N, 200)
        comp, U, base, slope = comp[s], U[s], base[s], slope[s]
    n = len(U)
    Z = complete_ra(rng, n)
    D = ((Z == 1) & comp).astype(float)
    return pd.DataFrame({"Z": Z, "D": D, "X": comp.astype(float), "Y": base + slope * D + U, "inq": 0.5})


def draw_18_10(rng, effect_size=0.35):
    units = np.repeat(np.arange(1, 101), 3)
    periods = np.tile(np.arange(1, 4), 100)
    u_unit, u_time = rng.normal(size=100), rng.normal(size=3)
    U = rng.normal(size=300)
    y0 = scale(u_unit[units - 1] + u_time[periods - 1] + periods + U)
    wave = cluster_ra(rng, units, prob_each=[1 / 3] * 3) + 1
    Z = (periods >= wave).astype(float)
    return pd.DataFrame({"units": units, "periods": periods, "Z": Z, "Y": y0 + effect_size * Z, "inq": effect_size})


def draw_18_11(rng, n_units=100, effect_size=0.35):
    u_unit, U = rng.normal(size=n_units), rng.normal(size=n_units)
    Z = complete_ra(rng, n_units, m=n_units // 2)
    return pd.DataFrame({"Z": Z, "Y": scale(u_unit + U) + effect_size * Z, "inq": effect_size})


def draw_18_12(rng):
    g = np.repeat(np.arange(1, 51), 20)
    gs = np.repeat(rng.normal(size=50), 20)
    ish = rng.normal(size=1000)
    S = cluster_ra(rng, g)                                  # 1 = high saturation
    Z = block_ra(rng, g, prob_unit=np.where(S == 1, 0.75, 0.25))
    Y = 0.2 * Z + 0.1 * (S == 0) + 0.5 * (S == 1) + gs + ish
    return pd.DataFrame({"group": g, "S": S, "Z": Z, "Y": Y, "inq_s": 0.4, "inq_z": 0.2})


def draw_19_1(rng):
    N = 1000
    X = rng.normal(size=(N, 10))
    U = rng.normal(size=N)
    Z = (rng.random(N) < 0.5).astype(float)
    tau = X[:, 0] + X[:, 1] ** 2 + np.exp(X[:, 2]) + X[:, 2] * X[:, 3]
    return pd.DataFrame({"Z": Z, "Y": Z * tau + U, "inq": tau.mean()})


def draw_19_2(rng, kappa=2.0, delta=0.8, alpha=0.5):
    """Declaration 19.2: two-round bargaining; a share alpha of norm-following
    proposers offer 0.75, the others the equilibrium offer (delta for Z = 1,
    1 - delta for Z = 0); offers are Beta with mean pi and precision kappa."""
    N = 200
    typ = (rng.random(N) < alpha).astype(float)
    Z = complete_ra(rng, N)
    pi = typ * 0.75 + (1 - typ) * (Z * delta + (1 - Z) * (1 - delta))
    y = rng.beta(pi * kappa, (1 - pi) * kappa)
    return pd.DataFrame({"type": typ, "Z": Z, "Y": y, "inq_k": kappa, "inq_d": delta, "inq_a": alpha})


def draw_19_3(rng, mu=0.2, tau=0.0):
    N = 200
    se = np.maximum(0.1, np.abs(rng.normal(0.8, 0.5, N)))
    theta = rng.normal(mu, tau, N)
    return pd.DataFrame({"site": np.arange(1, N + 1), "std_error": se, "estimate": rng.normal(theta, se)})


def draw_19_4(rng, coordination="high"):
    sizes, probs, icpt = [500, 1000, 1500, 2000, 2500], [0.5, 0.5, 0.6, 0.7, 0.8], np.arange(1, 6)
    tau1 = rng.normal(np.linspace(0, 0.3, 5), 0.1)
    tau2 = rng.normal(0.3, 0.2, 5)
    tau = tau1 if coordination == "high" else np.maximum(tau1, tau2)
    site = np.repeat(np.arange(1, 6), sizes)
    U = rng.normal(size=len(site))
    Z = block_ra(rng, site, block_prob=probs)
    Y = icpt[site - 1] + tau[site - 1] * Z + U
    return pd.DataFrame({"site": site, "Z": Z, "Y": Y, "inq_impl": tau.mean(), "inq_common": tau1.mean()})


def draw_23_1(rng, model):
    N = 100
    U = rng.normal(size=N)
    X = rng.normal(size=N)
    if model == 1:
        Z = (rng.random(N) < 1 / (1 + np.exp(-0.5))).astype(float)
        Y = 0.1 * Z + 0.25 * X + U
    elif model == 2:
        Z = (rng.random(N) < 1 / (1 + np.exp(-(0.5 + X)))).astype(float)
        Y = 0.1 * Z + 0.25 * X + U
    else:
        Z = (rng.random(N) < 1 / (1 + np.exp(-0.5))).astype(float)
        Y = 0.1 * Z + U
        X = 0.1 * Z + 5 * Y + rng.normal(size=N)
    return pd.DataFrame({"Z": Z, "X": X, "Y": Y, "inq": 0.1})
