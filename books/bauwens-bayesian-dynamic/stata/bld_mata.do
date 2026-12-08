* Mata helpers of the reference runs (the counterparts of bldfit.py).
mata:
mata clear

// pput(): write estimates to the parity file, one row per term (se 0 when omitted)
void pput(string scalar id, string rowvector names, real vector b, | real vector se, real scalar N)
{
    real scalar j
    string scalar s
    for (j = 1; j <= length(b); j++) {
        s = (args() >= 4 ? strofreal(se[j], "%21.0g") : "0")
        stata(`"file write pfile ""' + id + "," + names[j] + "," + strtrim(strofreal(b[j], "%21.0g")) + "," + strtrim(s) + `"" _n"')
    }
    if (args() == 5) stata(`"file write pfile ""' + id + ",_N," + strofreal(N) + `"," _n"')
}

real colvector simpw(real scalar n)
{
    real colvector w
    real scalar i
    w = J(n, 1, 2)
    for (i = 2; i <= n; i = i + 2) w[i] = 4
    w[1] = 1
    w[n] = 1
    return(w)
}

real colvector trapw(real scalar n)
{
    real colvector w
    w = J(n, 1, 1)
    w[1] = .5
    w[n] = .5
    return(w)
}

real colvector grid(real scalar lo, real scalar hi, real scalar n)
{
    return(lo :+ (hi - lo) / (n - 1) * (0::n-1))
}

// the book's pond(j) weights and the weighted sum of lagged squares
real colvector lagsum(real colvector x2, real scalar p)
{
    real scalar n, j
    real colvector s
    n = rows(x2)
    s = J(n - p, 1, 0)
    for (j = 1; j <= p; j++) s = s + 2 * (p + 1 - j) / (p * (p + 1)) * x2[|p + 1 - j \ n - j|]
    return(s)
}

// simp2 of ARCH.prg / ARCHA.prg: moments of a kernel tabulated on a grid
// (rows omega = gas, columns alpha = cas); returns
// (m_a, sd_a, m_w, sd_w, cov, corr, kurt) and the normalised weights in wxf
real rowvector simp2(real matrix logxf, real colvector gas, real colvector cas, | real matrix wxf)
{
    real scalar n_g, n_c, hga, hca, intg, eca, vca, ega, vga, cov, ekurt
    real matrix xf, W
    real colvector castrc, kurts
    n_g = rows(gas)
    n_c = rows(cas)
    hga = (gas[n_g] - gas[1]) / (n_g - 1)
    hca = (cas[n_c] - cas[1]) / (n_c - 1)
    xf = exp(logxf :- max(logxf))
    W = (simpw(n_g) * simpw(n_c)') * hca * hga / 9
    intg = sum(xf :* W)
    xf = xf / intg
    eca = sum(xf :* W :* cas')
    vca = sum(xf :* W :* (cas:^2)') - eca^2
    ega = sum(xf :* W :* gas)
    vga = sum(xf :* W :* gas:^2) - ega^2
    cov = sum(xf :* W :* gas :* cas') - ega * eca
    castrc = cas :* (cas :< sqrt(1/3))
    kurts = 3 * (1 :+ castrc) :* (1 :- castrc) :/ (1 :- 3 * castrc:^2)
    ekurt = sum(xf :* W :* kurts')
    wxf = xf :* W
    return((eca, sqrt(vca), ega, sqrt(vga), cov, cov / sqrt(vca * vga), ekurt))
}

// maximum likelihood with optimize(): d0 evaluator, Newton-Raphson, OIM
// (technique "bfgs 200 nr 1000" starts far from the maximum with BFGS steps)
void mlfit(pointer(function) scalar f, real rowvector b0, real rowvector b, real matrix V, | string scalar tech)
{
    transmorphic S
    S = optimize_init()
    optimize_init_evaluator(S, f)
    optimize_init_evaluatortype(S, "d0")
    optimize_init_params(S, b0)
    optimize_init_technique(S, (args() == 5 ? tech : "nr"))
    optimize_init_singularHmethod(S, "hybrid")
    optimize_init_conv_ptol(S, 1e-12)
    optimize_init_conv_vtol(S, 1e-14)
    optimize_init_conv_nrtol(S, 1e-12)
    optimize_init_conv_maxiter(S, 500)
    optimize_init_tracelevel(S, "none")
    b = optimize(S)
    V = optimize_result_V_oim(S)
}
end
