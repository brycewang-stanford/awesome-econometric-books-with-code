"""Stata's ``tssmooth exponential``, written out in NumPy.

StatsPAI has no exponential smoother. Stata starts the recursion at the
mean of the first half of the sample and picks the smoothing constant that
minimises the sum of squared one-step forecast errors; this follows
[TS] tssmooth exponential (the same helper as the Becketti book's
``bk_smooth.exponential``).
"""
from __future__ import annotations

import numpy as np
from scipy import optimize


def exponential(x, alpha: float | None = None, forecast: int = 0):
    """S_t = a x_t + (1 - a) S_{t-1}; returns the forecasts S_{t-1} of x_t
    (and ``forecast`` more periods) and a dict with alpha, S_0 and the RSS."""
    x = np.asarray(x, float)
    start = x[: len(x) // 2].mean()

    def run(a):
        s, out = start, np.empty(len(x) + forecast)
        for t, v in enumerate(x):
            out[t] = s
            s = a * v + (1 - a) * s
        out[len(x):] = s
        return out

    if alpha is None:
        alpha = optimize.minimize_scalar(lambda a: ((x - run(a)[: len(x)]) ** 2).sum(),
                                         bounds=(1e-6, 1 - 1e-9), method="bounded",
                                         options={"xatol": 1e-10}).x
    out = run(alpha)
    rss = ((x - out[: len(x)]) ** 2).sum()
    return out, {"alpha": alpha, "s1_0": start, "rss": rss, "rmse": np.sqrt(rss / len(x))}
