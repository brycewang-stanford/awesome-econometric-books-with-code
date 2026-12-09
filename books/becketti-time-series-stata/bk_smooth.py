"""Stata's tssmooth smoothers, written out in NumPy.

The chapters use sp.tssmooth (StatsPAI 1.48.0), which follows the same
formulas and start-up rules of [TS] tssmooth. Only `gdp-1.do` in Chapter 4
still uses `hwinters` from here: on that series the sum of squared errors
has two local minima in beta, and this bounded search stops at the one
Stata reports, where sp.tssmooth finds the lower one.
"""
from __future__ import annotations

import numpy as np
from scipy import optimize


def _n_pre(n: int, samp0: int | None) -> int:
    return samp0 if samp0 is not None else n // 2


def exponential(x, alpha: float | None = None, s0: float | None = None, samp0: int | None = None, forecast: int = 0):
    """tssmooth exponential: S_t = a x_t + (1 - a) S_{t-1}. The new variable
    holds S_{t-1}, the forecast of x_t; S_0 is the mean of the first half of
    the sample unless s0() is given. Without alpha, the coefficient that
    minimises the sum of squared forecast errors is found on (0, 1)."""
    x = np.asarray(x, float)
    start = float(s0) if s0 is not None else x[:_n_pre(len(x), samp0)].mean()

    def run(a):
        s, out = start, np.empty(len(x) + forecast)
        for t, v in enumerate(x):
            out[t] = s
            s = a * v + (1 - a) * s
        out[len(x):] = s
        return out

    if alpha is None:
        alpha = optimize.minimize_scalar(lambda a: ((x - run(a)[:len(x)]) ** 2).sum(), bounds=(1e-6, 1 - 1e-9),
                                         method="bounded", options={"xatol": 1e-10}).x
    out = run(alpha)
    return out, {"alpha": alpha, "s1_0": start, "rss": ((x - out[:len(x)]) ** 2).sum()}


def dexponential(x, alpha: float | None = None, samp0: int | None = None, forecast: int = 0):
    """tssmooth dexponential: S1_t = a x_t + (1 - a) S1_{t-1},
    S2_t = a S1_t + (1 - a) S2_{t-1}. The new variable holds S2_t in the
    sample and a_T + b_T h after it. S1_0 and S2_0 come from the regression of
    x on time over the first half of the sample."""
    x = np.asarray(x, float)
    m = _n_pre(len(x), samp0)
    t = np.arange(1, m + 1)
    b, a = np.polyfit(t, x[:m], 1)

    def run(al):
        r = (1 - al) / al
        s1, s2 = a - r * b, a - 2 * r * b
        init = (s1, s2)
        out = np.empty(len(x) + forecast)
        fc = np.empty(len(x))
        for i, v in enumerate(x):
            fc[i] = 2 * s1 - s2 + (al / (1 - al)) * (s1 - s2)
            s1 = al * v + (1 - al) * s1
            s2 = al * s1 + (1 - al) * s2
            out[i] = s2
        level, slope = 2 * s1 - s2, (al / (1 - al)) * (s1 - s2)
        out[len(x):] = level + slope * np.arange(1, forecast + 1)
        return out, fc, init

    if alpha is None:
        alpha = optimize.minimize_scalar(lambda al: ((x - run(al)[1]) ** 2).sum(), bounds=(1e-6, 1 - 1e-6),
                                         method="bounded", options={"xatol": 1e-10}).x
    out, fc, init = run(alpha)
    return out, {"alpha": alpha, "s1_0": init[0], "s2_0": init[1], "rss": ((x - fc) ** 2).sum()}


def hwinters(x, alpha: float | None = None, beta: float | None = None, samp0: int | None = None, forecast: int = 0):
    """tssmooth hwinters (Holt's linear method): a_t = al x_t + (1 - al)(a_{t-1} + b_{t-1}),
    b_t = be (a_t - a_{t-1}) + (1 - be) b_{t-1}. The new variable holds the
    forecast a_{t-1} + b_{t-1} of x_t, then a_T + b_T h. a_0 and b_0 are the
    intercept and slope of x on time (1, 2, ...) over the first samp0
    observations (default: half the sample)."""
    x = np.asarray(x, float)
    m = _n_pre(len(x), samp0)
    b0, a0 = np.polyfit(np.arange(1, m + 1), x[:m], 1)

    def run(p):
        al, be = p
        a, b = a0, b0
        out = np.empty(len(x) + forecast)
        for i, v in enumerate(x):
            out[i] = a + b
            a_new = al * v + (1 - al) * (a + b)
            b = be * (a_new - a) + (1 - be) * b
            a = a_new
        out[len(x):] = a + b * np.arange(1, forecast + 1)
        return out

    if alpha is None:
        res = optimize.minimize(lambda p: ((x - run(p)[:len(x)]) ** 2).sum(), x0=[0.5, 0.5],
                                bounds=[(0, 1), (0, 1)], method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-12})
        alpha, beta = res.x
    out = run((alpha, beta))
    return out, {"alpha": alpha, "beta": beta, "s1_0": a0, "s2_0": b0, "rss": ((x - out[:len(x)]) ** 2).sum()}


def ma(x, weights, center: int):
    """tssmooth ma with weights(w_-k ... <w_0> ... w_l): a weighted average
    that, near the ends, uses the weights of the terms that exist."""
    x = np.asarray(x, float)
    w = np.asarray(weights, float)
    out = np.empty(len(x))
    for t in range(len(x)):
        num = den = 0.0
        for j, wj in enumerate(w):
            s = t + j - center
            if 0 <= s < len(x):
                num += wj * x[s]
                den += wj
        out[t] = num / den
    return out


def _median(x, span):
    """Running median of an odd span; near the ends the span shrinks to the
    longest odd window that fits, and the end points are copied."""
    x = np.asarray(x, float)
    out = x.copy()
    h = span // 2
    for t in range(len(x)):
        k = min(h, t, len(x) - 1 - t)
        out[t] = np.median(x[t - k:t + k + 1])
    return out


def _hanning(x):
    """Hanning, (x_{t-1} + 2 x_t + x_{t+1})/4; tssmooth nl copies the end points."""
    x = np.asarray(x, float)
    out = x.copy()
    out[1:-1] = (x[:-2] + 2 * x[1:-1] + x[2:]) / 4
    return out


def _endpoint(y, x):
    """Tukey's end-point rule (E): the median of the data value, the smoothed
    neighbour and the straight-line extrapolation of the next two."""
    y = y.copy()
    y[0] = np.median([x[0], y[1], 3 * y[1] - 2 * y[2]])
    y[-1] = np.median([x[-1], y[-2], 3 * y[-2] - 2 * y[-3]])
    return y


def nl(x, smoother: str):
    """tssmooth nl for smoothers built from running medians (digits),
    hanning (h) and the end-point rule (e), applied left to right."""
    x = np.asarray(x, float)
    y = x.copy()
    for ch in smoother:
        if ch.isdigit():
            y = _median(y, int(ch))
        elif ch == "h":
            y = _hanning(y)
        elif ch == "e":
            y = _endpoint(y, x)
        else:
            raise ValueError(f"smoother {ch!r} is not implemented")
    return y
