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
# # Chapter 5 — Discovery
#
# Imai, *Quantitative Social Science* (2017), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `DISCOVERY/discovery.R`; Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# Text (who wrote the disputed *Federalist Papers*?), networks (marriages
# in Renaissance Florence, Twitter among US senators) and spatial data.
#
# **What is compared.** The authorship regression, its fitted values,
# leave-one-out cross-validation and the predictions for the disputed
# essays; degree, closeness, betweenness and PageRank of both networks
# (`sp.network_graph`, `sp.degree_centrality`, `sp.closeness_centrality`,
# `sp.betweenness_centrality`, `sp.pagerank`) against the same quantities
# computed in Mata; and the book's own PageRank loop.
#
# **What is not.** The word frequencies come from the book's text
# processing (`tm`: lower case, white space, punctuation, numbers, words of
# three letters or more), redone with regular expressions below; they
# reproduce the book's table of average frequencies to every printed digit,
# and the do-file reads them (`<cache>/sim/ch05_tfm.csv`), so the text
# processing itself is not checked by Stata. Left out: the stemmed
# tf-idf matrix and its k-means topics (Porter stemming, random starts; no
# StatsPAI or Stata counterpart), the word clouds, and the maps of Section
# 5.3, which draw but compute nothing.
#
# Original code for this chapter: [`DISCOVERY/`](original/DISCOVERY/)
# ([sources and licence](original/README.md)).

# %%
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from qss_data import federalist, qss, sim_path
from qssfit import scalars, series

# %% [markdown]
# ## 5.1.2 The document-term matrix
#
# R: `tm_map()` with `tolower`, `stripWhitespace`, `removePunctuation`,
# `removeNumbers`, then `DocumentTermMatrix()`, whose default tokenizer
# splits on white space and keeps words of three or more characters. The
# term frequency per 1,000 words of ten function words, and their average
# over the essays of Hamilton and of Madison.

# %%
def prep(text: str) -> list[str]:
    t = text.lower()
    t = re.sub(r"\s+", " ", t)
    t = re.sub(r"[!\"#$%&'()*+,\-./:;<=>?@\[\\\]^_`{|}~]+", "", t)  # [[:punct:]]
    t = re.sub(r"[0-9]+", "", t)
    return [w for w in t.split() if len(w) >= 3]


words = ["although", "always", "commonly", "consequently", "considerable", "enough", "there", "upon",
         "while", "whilst"]
tokens = [prep(d) for d in federalist()]
tfm = pd.DataFrame([[tk.count(w) / len(tk) * 1000 for w in words] for tk in tokens], columns=words,
                   index=range(1, 86))
tfm.to_csv(sim_path("ch05_tfm.csv"), index_label="essay")
hamilton = [1, *range(6, 10), *range(11, 14), *range(15, 18), *range(21, 37), *range(59, 62), *range(65, 86)]
madison = [10, 14, *range(37, 49), 58]
tfm_ave = pd.DataFrame([tfm.loc[hamilton].mean(), tfm.loc[madison].mean()], index=["Hamilton", "Madison"])
print(tfm_ave.round(4).to_string())

# %% [markdown]
# ## 5.1.4 Authorship prediction
#
# R: `lm(author ~ upon + there + consequently + whilst)` with author = 1 for
# Hamilton and −1 for Madison, the standard deviation of the fitted values,
# and the share of each author's essays classified correctly.

# %%
author = pd.concat([tfm.loc[hamilton].assign(author=1.0), tfm.loc[madison].assign(author=-1.0)])
sec5_1_fit = sp.regress("author ~ upon + there + consequently + whilst", data=author)
fitted = np.asarray(sec5_1_fit.fitted_values())
sec5_1_fitted = scalars(sd=np.std(fitted, ddof=1), hamilton=(fitted[author.author == 1] > 0).mean(),
                        madison=(fitted[author.author == -1] < 0).mean())
print(sec5_1_fit.summary())
print(sec5_1_fitted.params)

# %% [markdown]
# ## 5.1.5 Cross-validation
#
# R: leave each essay out, refit, predict it, and the share classified
# correctly; then the predictions for the eleven disputed essays (49–57,
# 62, 63).

# %%
loo = np.empty(len(author))
for i in range(len(author)):
    sub = sp.regress("author ~ upon + there + consequently + whilst", data=author.drop(author.index[i]))
    loo[i] = np.asarray(sub.predict(newdata=author.iloc[[i]]))[0]
sec5_1_loo = scalars(hamilton=(loo[author.author == 1] > 0).mean(), madison=(loo[author.author == -1] < 0).mean())
sec5_1_loo_pred = series(loo, "e")
disputed = [49, *range(50, 58), 62, 63]
pred = np.asarray(sec5_1_fit.predict(newdata=tfm.loc[disputed]))
sec5_1_disputed = series(pred, "d")
print(sec5_1_loo.params)
print(pd.Series(pred, index=disputed).round(3))
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(hamilton, fitted[author.author == 1], "rs", madison, fitted[author.author == -1], "bo",
        disputed, pred, "k^")
ax.axhline(0, ls="--")
ax.set_xlabel("Federalist Papers")
ax.set_ylabel("Predicted values")
plt.show()

# %% [markdown]
# ## 5.2.1–5.2.2 Marriage network in Renaissance Florence
#
# R (igraph): `degree()`, `closeness()`, `betweenness()` of the undirected
# network of 16 families. Closeness is defined differently: igraph's (and
# the book's) is 1 / (sum of distances to the families a family can reach),
# while `sp.closeness_centrality` applies the Wasserman–Faust correction
# for disconnected networks, (r / T) (r / (n − 1)) with r the number of
# families reached and T the sum of distances. The book's number is the
# StatsPAI one times (n − 1) / r²; for the 15 connected families that is
# 15 / 196 (Medici: 0.52267 × 15 / 196 = 0.04 = 1 / 25). PUCCI, isolated,
# has 0 (R: NaN).

# %%
florence = qss("DISCOVERY", "florentine.csv").set_index("FAMILY")
g = sp.network_graph(florence.to_numpy(float), node_labels=list(florence.index))
sec5_2_flo_degree = series(sp.degree_centrality(g, normalized=False), "v")
close = sp.closeness_centrality(g)
sec5_2_flo_closeness = series(close, "v")
sec5_2_flo_betweenness = series(sp.betweenness_centrality(g, normalized=False), "v")
book_closeness = close * 15 / 14 ** 2
print(pd.DataFrame({"degree": sec5_2_flo_degree.params.values, "closeness (W-F)": close.values,
                    "closeness (book)": book_closeness.values,
                    "betweenness": sec5_2_flo_betweenness.params.values}, index=florence.index).round(4))

# %% [markdown]
# ## 5.2.3–5.2.4 Twitter-following network
#
# R: the directed network of who follows whom among 91 senators; in- and
# out-degree (the three senators with the most of each), closeness along
# incoming and outgoing paths (StatsPAI's closeness follows out-ties, so the
# incoming version is computed on the transposed network), betweenness
# along directed paths and with the ties taken as undirected, and
# PageRank. Directed betweenness and PageRank equal igraph's (the book's).
# The undirected betweenness does not: the book's
# `betweenness(twitter.adj, directed = FALSE)` keeps a mutual follow as two
# parallel ties, which doubles the shortest paths through it, whereas here
# (and in Stata) the network is first made a simple undirected graph, as
# igraph's `as_undirected(mode = "collapse")` would (first senator: 9.060
# against the book's 8.783).

# %%
twitter = qss("DISCOVERY", "twitter-following.csv")
senator = qss("DISCOVERY", "twitter-senator.csv")
idx = {s: i for i, s in enumerate(senator.screen_name)}
A = np.zeros((len(senator), len(senator)))
for a, b in zip(twitter.following, twitter.followed):
    A[idx[a], idx[b]] = 1.0
np.fill_diagonal(A, 0.0)
pd.DataFrame(A).to_csv(sim_path("ch05_twitter_adj.csv"), index=False, header=False)
gd = sp.network_graph(A, directed=True, node_labels=list(senator.screen_name))
senator["indegree"] = sp.degree_centrality(gd, mode="in", normalized=False).to_numpy()
senator["outdegree"] = sp.degree_centrality(gd, mode="out", normalized=False).to_numpy()
sec5_2_tw_indegree = series(senator.indegree, "v")
sec5_2_tw_outdegree = series(senator.outdegree, "v")
print(senator.sort_values("indegree", ascending=False, kind="stable").head(3))
print(senator.sort_values("outdegree", ascending=False, kind="stable").head(3))
sec5_2_tw_close_out = series(sp.closeness_centrality(gd), "v")
sec5_2_tw_close_in = series(sp.closeness_centrality(sp.network_graph(A.T, directed=True)), "v")
sec5_2_tw_btw_directed = series(sp.betweenness_centrality(gd, normalized=False), "v")
gu = sp.network_graph(np.maximum(A, A.T))
sec5_2_tw_btw_undirected = series(sp.betweenness_centrality(gu, normalized=False), "v")
senator["pagerank"] = sp.pagerank(gd).to_numpy()
sec5_2_tw_pagerank = series(senator.pagerank, "v")
col = senator.party.map({"D": "blue", "R": "red", "I": "black"})
fig, ax = plt.subplots(1, 2, figsize=(9, 4))
ax[0].scatter(sec5_2_tw_close_in.params, sec5_2_tw_close_out.params, c=col, s=12)
ax[0].set_title("Closeness")
ax[1].scatter(sec5_2_tw_btw_directed.params, sec5_2_tw_btw_undirected.params, c=col, s=12)
ax[1].set_title("Betweenness")
plt.show()
print(senator.sort_values("pagerank", ascending=False).head(5)[["name", "party", "pagerank"]])

# %% [markdown]
# ## The book's PageRank function
#
# R: the book's own `PageRank()`, which updates the scores of a four-node
# network one node at a time (each update uses the scores already updated
# in the same pass) and stops when no score moves by more than 0.001;
# printed result 0.2213090 0.4316623 0.2209565 0.1315563. `sp.pagerank` on
# the same network iterates to convergence instead.

# %%
adj = np.array([[0, 1, 0, 1], [1, 0, 1, 0], [0, 1, 0, 0], [0, 1, 0, 0]], float)
d, n = 0.85, 4
deg = adj.sum(axis=1)
pr = np.full(n, 1 / n)
diff = 100.0
while diff > 0.001:
    pre = pr.copy()
    for j in range(n):
        pr[j] = (1 - d) / n + d * np.sum(adj[:, j] * pr / deg)
    diff = np.max(np.abs(pr - pre))
sec5_2_book_pagerank = series(pr, "v")
sec5_2_toy_pagerank = series(sp.pagerank(sp.network_graph(adj, directed=True)), "v")
print(pr, sec5_2_toy_pagerank.params.values)
