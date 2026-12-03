*! pets -- ETS(error, trend, season) by maximum likelihood in Mata (Stata
*! has no ETS command). State space of Hyndman et al. (2008): additive
*! errors minimise n*log(SSE); multiplicative errors minimise
*! n*log(sum e^2) + 2*sum log|mu|. The "usual" bounds of R's forecast /
*! statsforecast: alpha, beta, gamma in [1e-4, 0.9999] with beta <= alpha
*! and gamma <= 1 - alpha, phi in [0.8, 0.98]; outside them the criterion
*! is a penalty. The m initial seasonal states sum to 0 (additive) or m
*! (multiplicative). Nelder-Mead from heuristic starting states, restarted
*! until the criterion stops improving.
*! Written: alpha [beta gamma phi], l [b s0 s-1 ...], ll, f1..fh, with the
*! log-likelihood in the convention of forecast/statsforecast, -criterion/2.
program define pets
    version 18
    syntax anything(name=id) , Var(varname) Error(string) Trend(string) ///
        Season(string) [M(integer 1) PHI(real -1) H(integer 0)]
    mata: _pets("`var'", "`error'", "`trend'", "`season'", `m', `phi', `h')
    local names $PETS_NAMES
    local k = 0
    foreach nm of local names {
        local ++k
        pnum `id' `nm' _pets_out[`k',1]
    }
end

mata:
struct etsspec {
    string scalar err, tr, se
    real scalar m, phifix
}

// unpack theta -> par (alpha, beta, gamma, phi) and states x0
void _ets_unpack(real rowvector th, struct etsspec scalar S,
                 real scalar a, real scalar b, real scalar g, real scalar ph,
                 real scalar l, real scalar bb, real colvector s)
{
    real scalar k
    k = 1
    a = 1e-4 + (0.9999 - 1e-4) * invlogit(th[k++])
    b = 0
    g = 0
    ph = 1
    bb = 0
    if (S.tr != "N") b = 1e-4 + (a - 1e-4) * invlogit(th[k++])
    if (S.se != "N") g = 1e-4 + (1 - a - 1e-4) * invlogit(th[k++])
    if (S.tr == "Ad") {
        if (S.phifix > 0) ph = S.phifix
        else ph = 0.8 + 0.18 * invlogit(th[k++])
    }
    l = th[k++]
    if (S.tr != "N") bb = th[k++]
    if (S.se != "N") {
        s = th[|k \ k + S.m - 2|]'
        s = s \ ((S.se == "A" ? 0 : S.m) - sum(s))
    }
    else s = J(0, 1, .)
}

real scalar _ets_crit(real rowvector th, real colvector y, struct etsspec scalar S,
                      real colvector e, real colvector mu, real rowvector xT)
{
    real scalar a, b, g, ph, l, bb, n, t, sea, base, lold, bold, ee
    real colvector s
    _ets_unpack(th, S, a, b, g, ph, l, bb, s)
    n = rows(y)
    e = J(n, 1, .)
    mu = J(n, 1, .)
    for (t = 1; t <= n; t++) {
        base = l + ph * bb
        sea = 0
        if (S.se != "N") sea = s[S.m]
        if (S.se == "M") mu[t] = base * sea
        else if (S.se == "A") mu[t] = base + sea
        else mu[t] = base
        if (S.err == "A") ee = y[t] - mu[t]
        else ee = (y[t] - mu[t]) / mu[t]
        e[t] = ee
        lold = l
        bold = bb
        if (S.err == "A") {
            if (S.se == "M") {
                l = base + a * ee / sea
                bb = ph * bold + b * ee / sea
                sea = sea + g * ee / base
            }
            else {
                l = base + a * ee
                bb = ph * bold + b * ee
                if (S.se == "A") sea = sea + g * ee
            }
        }
        else {
            if (S.se == "A") {
                l = base + a * mu[t] * ee
                bb = ph * bold + b * mu[t] * ee
                sea = sea + g * mu[t] * ee
            }
            else {
                l = base * (1 + a * ee)
                bb = ph * bold + b * base * ee
                if (S.se == "M") sea = sea * (1 + g * ee)
            }
        }
        if (S.se != "N") s = sea \ s[|1 \ S.m - 1|]
    }
    xT = (l, bb)
    if (S.se != "N") xT = xT, s'
    if (S.err == "A") return(n * ln(sum(e:^2)))
    if (min(mu) <= 0) return(1e10)
    return(n * ln(sum(e:^2)) + 2 * sum(ln(abs(mu))))
}

void _ets_eval(real scalar todo, real rowvector th, real colvector y,
               struct etsspec scalar S, real scalar v, g, H)
{
    real colvector e, mu
    real rowvector xT
    v = -_ets_crit(th, y, S, e, mu, xT)
}

void _pets(string scalar var, string scalar err, string scalar tr, string scalar se,
           real scalar m, real scalar phifix, real scalar h)
{
    struct etsspec scalar S
    real colvector y, e, mu, s, f, out
    real rowvector th, xT, d
    real scalar n, l0, b0, k, best, prev, it, a, b, g, ph, l, bb, j, base, n2
    string scalar names
    transmorphic O
    S.err = err
    S.tr = tr
    S.se = se
    S.m = m
    S.phifix = phifix
    y = st_data(., var)
    n = rows(y)
    // heuristic starting values
    if (se != "N") {
        n2 = 2 * m
        l0 = mean(y[|1 \ m|])
        b0 = (mean(y[|m + 1 \ n2|]) - l0) / m
        s = (se == "A" ? y[|1 \ m|] :- l0 : y[|1 \ m|] :/ l0)
        s = s[m..1]                       // s0 = most recent first
        s = (se == "A" ? s :- mean(s) : s :* (m / sum(s)))
    }
    else {
        l0 = y[1]
        b0 = (n > 1 ? y[2] - y[1] : 0)
    }
    // starts: alpha (and beta, gamma as fractions of their ranges) on a
    // small grid, phi in the middle of its range; Nelder-Mead restarted
    // from each solution until the criterion stops improving
    real rowvector thbest, st
    real scalar fbest, ia, ib, fv
    real colvector agrid, fgrid
    agrid = (-2 \ 0 \ 2 \ 6)
    fgrid = (-3 \ 0)
    fbest = .
    for (ia = 1; ia <= rows(agrid); ia++) {
        for (ib = 1; ib <= (tr != "N" | se != "N" ? rows(fgrid) : 1); ib++) {
            st = (agrid[ia])
            if (tr != "N") st = st, fgrid[ib]
            if (se != "N") st = st, fgrid[ib]
            if (tr == "Ad" & phifix <= 0) st = st, 0
            st = st, l0
            if (tr != "N") st = st, b0
            if (se != "N") st = st, s[|1 \ m - 1|]'
            th = st
            d = abs(th) :* 0.1 :+ 0.1
            best = .
            for (it = 1; it <= 50; it++) {
                O = optimize_init()
                optimize_init_evaluator(O, &_ets_eval())
                optimize_init_evaluatortype(O, "d0")
                optimize_init_technique(O, "nm")
                optimize_init_nmsimplexdeltas(O, d)
                optimize_init_params(O, th)
                optimize_init_argument(O, 1, y)
                optimize_init_argument(O, 2, S)
                optimize_init_conv_maxiter(O, 50000)
                optimize_init_conv_ptol(O, 1e-14)
                optimize_init_conv_vtol(O, 1e-16)
                optimize_init_tracelevel(O, "none")
                (void) _optimize(O)
                th = optimize_result_params(O)
                prev = best
                best = -optimize_result_value(O)
                if (prev < . & abs(prev - best) < 1e-11) break
                d = abs(th) :* 0.02 :+ 1e-3
            }
            fv = _ets_crit(th, y, S, e, mu, xT)
            if (fbest == . | fv < fbest) {
                fbest = fv
                thbest = th
            }
        }
    }
    th = thbest
    (void) _ets_crit(th, y, S, e, mu, xT)
    _ets_unpack(th, S, a, b, g, ph, l, bb, s)
    out = a
    names = "alpha_s"
    if (tr != "N") {
        out = out \ b
        names = names + " beta"
    }
    if (se != "N") {
        out = out \ g
        names = names + " gamma"
    }
    if (tr == "Ad") {
        out = out \ ph
        names = names + " phi"
    }
    out = out \ l
    names = names + " l"
    if (tr != "N") {
        out = out \ bb
        names = names + " b"
    }
    if (se != "N") {
        out = out \ s
        for (j = 0; j < m; j++) names = names + " s" + (j == 0 ? "0" : "m" + strofreal(j))
    }
    out = out \ (-0.5 * _ets_crit(th, y, S, e, mu, xT))
    names = names + " ll"
    // point forecasts from the final states
    if (h > 0) {
        f = J(h, 1, .)
        if (se != "N") s = xT[|3 \ cols(xT)|]'
        for (j = 1; j <= h; j++) {
            base = xT[1] + (tr == "Ad" ? sum(ph:^(1..j)) : (tr == "A" ? j : 0)) * xT[2]
            if (se == "A") f[j] = base + s[m - mod(j - 1, m)]
            else if (se == "M") f[j] = base * s[m - mod(j - 1, m)]
            else f[j] = base
            names = names + " f" + strofreal(j)
        }
        out = out \ f
    }
    st_matrix("_pets_out", out)
    st_global("PETS_NAMES", names)
}
end
