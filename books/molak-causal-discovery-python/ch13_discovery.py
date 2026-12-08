# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 13 — Causal discovery in action: PC, GES, LiNGAM, NOTEARS
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 13,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | Book (gCastle) | StatsPAI | Stata |
# |---|---|---|
# | `PC()` (Fisher-z tests) | `sp.pc_algorithm(df)` | the tests themselves: `pcorr`, `regress` |
# | `GES(criterion='bic')` | `sp.ges(df)` | — |
# | `ICALiNGAM`, `DirectLiNGAM` | `sp.lingam(df)` | `regress` of each variable on those before it |
# | `NotearsNonlinear`, `GOLEM` | `sp.notears(df)` (linear NOTEARS) | — |
# | `PrioriKnowledge` + `PC` | `sp.pc_algorithm(required=..., forbidden=...)` | — |
# | `MetricsDAG` | `cdfit.shd_f1` (SHD, TPR, FDR, F1 as gCastle counts them) | — |
#
# **Data.** gCastle (`castle`) is not a dependency of this repository, and its
# graph and data generators (`DAG.scale_free`, `IIDSimulation`) draw from
# their own code paths, so the book's data cannot be regenerated. The port
# takes the true 10-node DAG the book prints (c5), simulates the linear SEM
# the same way gCastle does (each node is the sum of its parents plus
# standard normal, or exponential, noise) with `np.random.seed(18)`, and
# draws the small examples (c21, c28, c57) with the book's code. So the data
# are not the book's and the learned graphs and metrics can differ.
#
# **What is compared with Stata.** A discovery algorithm's output is a graph,
# not a number Stata can produce. What Stata can check is what the
# algorithms are built from: the partial-correlation tests behind PC's
# Fisher-z decisions on the four-node example (Example 13.1), and the LiNGAM
# weights, which are least-squares coefficients of each variable on the
# variables before it in the causal order (Example 13.2). The graphs and
# metrics are shown, not compared.
#
# **Not covered.** PC with the χ² and Cressie–Read tests for categorical data
# (c28–c35; `sp.pc_algorithm` has only the Fisher-z test), the additive
# noise model with GAMs and the HSIC test (c39–c50; `pygam` and gCastle's
# `ANMNonlinear`), the nonlinear-quadratic dataset, NOTEARS-MLP and GOLEM
# (c72–c75), and the plots.
#
# Original code for this chapter:
# [`Chapter_13.ipynb`](original/Chapter_13.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import linalg
import statspai as sp
from cdfit import scalars, shd_f1, write_sim

SEED = 18
np.random.seed(SEED)

# %% [markdown]
# ## The true DAG (c5) and a linear-Gaussian SEM (c7)

# %%
adj_matrix = np.zeros((10, 10))
for i, children in {0: [3], 1: [3, 6], 2: [5], 5: [3, 6], 6: [3, 4, 8], 7: [3, 4],
                    8: [3, 4], 9: [0, 4, 6]}.items():
    adj_matrix[i, children] = 1


def simulate_linear(W, n, noise="gauss"):
    """X_j = sum of the parents of j (weights W) + noise, in topological order."""
    d = W.shape[0]
    order, left = [], set(range(d))
    while left:
        ready = [j for j in sorted(left) if not any(W[i, j] for i in left)]
        order += ready
        left -= set(ready)
    X = np.zeros((n, d))
    for j in order:
        e = np.random.normal(0, 1, n) if noise == "gauss" else np.random.exponential(1, n)
        X[:, j] = X @ W[:, j] + e
    return pd.DataFrame(X, columns=[f"x{j}" for j in range(d)])


data10 = simulate_linear(adj_matrix, 10000)

# %% [markdown]
# ## PC on the 10-node data (c9–c18)
#
# Book: F1 0.8824, SHD 3, one undirected edge. (gCastle was asked for 17
# edges; the matrix it returned, and the book printed, has 16.)

# %%
pc = sp.pc_algorithm(data10)
pred_dag = pc["cpdag"].to_numpy()
print(shd_f1(pred_dag, adj_matrix), "undirected:", len(pc["undirected_edges"]))

# %% [markdown]
# ## The four-node collider example (c20–c25)
#
# P → R ← Q, R → S. PC finds the true graph (book: SHD 0, F1 1).

# %%
pc_dag = np.array([[0, 0, 1, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0]])
N = 1000
p = np.random.randn(N)
q = np.random.randn(N)
r = p + q + .1 * np.random.randn(N)
s = .7 * r + .1 * np.random.randn(N)
pcd = write_sim("ch13_pqrs", pd.DataFrame({"P": p, "Q": q, "R": r, "S": s}))
pc4 = sp.pc_algorithm(pcd)
print(pc4["cpdag"])
print(shd_f1(pc4["cpdag"].to_numpy(), pc_dag))

# %% [markdown]
# ## Example 13.1 — the conditional-independence tests behind PC
#
# PC with Fisher's z keeps or drops an edge by testing a partial correlation.
# Here: P and Q are marginally independent (no edge), P and S are independent
# given R (no edge), and P and Q become dependent given the collider R (which
# orients P → R ← Q). The partial correlation of a and b given Z is
# t / √(t² + df) from the regression of a on b and Z; the test is Fisher's z,
# p = 2Φ(−|atanh r|·√(n − |Z| − 3)), which `sp.partial_corr_pvalue` returns.
# Stata: `correlate`, `pcorr`, and the same formula.

# %%
def partial(a, b, Z=()):
    fit = sp.regress(f"{a} ~ {' + '.join([b, *Z])}", data=pcd)
    t, df = fit.tvalues[b], fit.df_resid
    pval = sp.partial_corr_pvalue(pcd[a].to_numpy(), pcd[b].to_numpy(),
                                  pcd[list(Z)].to_numpy() if Z else None)
    return t / np.sqrt(t ** 2 + df), pval


r_pq, p_pq = partial("P", "Q")
r_ps, p_ps = partial("S", "P", ["R"])
r_qs, p_qs = partial("S", "Q", ["R"])
r_pq_r, _ = partial("P", "Q", ["R"])
ex13_1 = scalars(r_PQ=r_pq, p_PQ=p_pq, r_PS_R=r_ps, p_PS_R=p_ps, r_QS_R=r_qs, p_QS_R=p_qs,
                 r_PQ_R=r_pq_r)
print(ex13_1)

# %% [markdown]
# ## GES (c36–c38)

# %%
ges = sp.ges(pcd)
print(ges)

# %% [markdown]
# ## LiNGAM on Gaussian and on non-Gaussian data (c51–c67)
#
# On the Gaussian four-node data LiNGAM cannot find the order (the book's
# ICA-LiNGAM also returns a wrong graph there). On uniform data it recovers
# a → c ← b, c → d with weights near 1, 1 and 0.7 (book: 1.003, 0.999, 0.7).

# %%
print(sp.lingam(pcd))
N = 10000
a = np.random.uniform(0, 1, N)
b = np.random.uniform(3, 6, N)
c = a + b + .1 * np.random.uniform(-2, 0, N)
d = .7 * c + .1 * np.random.uniform(0, 1, N)
lgd = write_sim("ch13_lingam", pd.DataFrame({"a": a, "b": b, "c": c, "d": d}))
lg = sp.lingam(lgd)
print(lg)

# %% [markdown]
# ## Example 13.2 — the LiNGAM weights
#
# Given the causal order it finds, DirectLiNGAM's weight matrix holds the
# least-squares coefficients of each variable on all the variables before it.
# The rows for c and d: Stata `regress c a b` and `regress d a b c`
# (the order found is b, a, c, d, so `a` on `b` would be the first row).

# %%
B = pd.DataFrame(lg.adjacency, index=lgd.columns, columns=lgd.columns)
print("order:", [lgd.columns[k] for k in lg.order])
ex13_2 = scalars(c_a=B.loc["c", "a"], c_b=B.loc["c", "b"], d_a=B.loc["d", "a"],
                 d_b=B.loc["d", "b"], d_c=B.loc["d", "c"])
print(ex13_2)

# %% [markdown]
# ## Is it a DAG? (c68–c71)
#
# NOTEARS's acyclicity function: tr(exp(A ∘ A)) − d = 0 exactly for a DAG.

# %%
def check_if_dag(A):
    return np.trace(linalg.expm(A * A)) - A.shape[0] == 0


print(check_if_dag(pc_dag), check_if_dag(np.array([[0, 1, 0], [1, 0, 0], [0, 1, 0]])))

# %% [markdown]
# ## PC, GES, LiNGAM and NOTEARS on linear data (c72–c75)
#
# The book compares five methods on 2,000 draws from a 15-edge scale-free DAG
# it does not print; the port uses the 16-edge DAG above, with Gaussian and
# exponential noise.

# %%
rows = []
for noise in ["gauss", "exp"]:
    dset = simulate_linear(adj_matrix, 2000, noise)
    res = sp.pc_algorithm(dset)
    graphs = {"PC": res["cpdag"].to_numpy(),
              "GES": (np.asarray(sp.ges(dset).adjacency) != 0).astype(int)}
    lg10 = sp.lingam(dset)
    graphs["LiNGAM"] = (np.abs(lg10.adjacency) > .05).astype(int).T
    nt = sp.notears(dset)
    graphs["NOTEARS"] = (np.asarray(nt["dag"]) != 0).astype(int)
    for m, G in graphs.items():
        rows.append({"data": f"linear_{noise}", "method": m, **shd_f1(G, adj_matrix)})
print(pd.DataFrame(rows).to_string(index=False))

# %% [markdown]
# ## PC with expert knowledge (c76–c79)
#
# Book: required edge 7 → 3, forbidden 0 → 9 and 8 → 6; F1 0.909, SHD 2.

# %%
dset = simulate_linear(adj_matrix, 2000)
pcp = sp.pc_algorithm(dset, required=[("x7", "x3")], forbidden=[("x0", "x9"), ("x8", "x6")])
print(shd_f1(pcp["cpdag"].to_numpy(), adj_matrix))
