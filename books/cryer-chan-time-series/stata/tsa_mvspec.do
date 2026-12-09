* tsa_mvspec.do -- pspec: astsa's mvspec (R's spec.pgram) in Mata (book-local).
* Linear detrending (or demeaning), split cosine taper, zero padding to a
* length with no prime factor above 5, |DFT|^2 / (n xfreq), frequency 0
* replaced by the mean of its neighbours, modified Daniell smoothing applied
* circularly (option daniell: the flat Daniell kernel of R's
* kernel("daniell", m)). Used by ch13.do, ch14.do and ch15.do (copied from
* the Shumway-Stoffer port).
mata:
real scalar tsa_nextn(real scalar n)
{
    real scalar N, m
    N = n - 1
    m = 0
    while (m != 1) {
        N++
        m = N
        while (mod(m, 2) == 0) m = m / 2
        while (mod(m, 3) == 0) m = m / 3
        while (mod(m, 5) == 0) m = m / 5
    }
    return(N)
}

/* mvspec(x, spans, taper, detrend, fast) of x observed xfreq times per unit:
   the spectrum at frequencies k/N, k = 1..floor(N/2), and its df.
   detrend: 1 removes a line (mvspec's default), 2 the mean (demean=TRUE),
   0 nothing */
real colvector tsa_mvspec(real colvector x0, real rowvector spans, real scalar taper,
                         real scalar detrend, real scalar fast, real scalar xfreq,
                         real scalar df, | real scalar flat)
{
    real scalar n0, N, m, K, j, k, i, M, u2, u4, Lh
    real colvector x, w, I, pg, kern, kd, kc, sm
    real matrix X, A
    if (args() < 8) flat = 0
    n0 = rows(x0)
    x = x0
    if (detrend == 1) {
        X = J(n0, 1, 1), (1::n0)
        x = x0 - X * qrsolve(X, x0)
    }
    if (detrend == 2) x = x0 :- mean(x0)
    m = floor(n0 * taper)
    if (m > 0) {
        w = 0.5 * (1 :- cos(pi() * (2 * (1::m) :- 1) / (2 * m)))
        x[|1 \ m|] = x[|1 \ m|] :* w
        x[|n0 - m + 1 \ n0|] = x[|n0 - m + 1 \ n0|] :* w[m::1]
    }
    u2 = 1 - (5 / 8) * taper * 2
    u4 = 1 - (93 / 128) * taper * 2
    N = fast ? tsa_nextn(n0) : n0
    if (N > n0) x = x \ J(N - n0, 1, 0)
    /* |DFT|^2 / (n0 xfreq) at k = 0..floor(N/2), mirrored to k = 0..N-1 */
    K = floor(N / 2)
    A = (2 * pi() / N) * ((0::N - 1) * (0..K))
    I = (((x' * cos(A)) :^ 2 + (x' * sin(A)) :^ 2) / (n0 * xfreq))'
    pg = J(N, 1, .)
    for (k = 0; k < N; k++) pg[k + 1] = I[min((k, N - k)) + 1]
    pg[1] = 0.5 * (pg[2] + pg[N])
    /* modified Daniell kernels (flat: Daniell), applied circularly */
    kern = 1
    for (j = 1; j <= cols(spans); j++) {
        m = floor(spans[j] / 2)
        kd = J(2 * m + 1, 1, 1 / (2 * m))
        kd[1] = kd[2 * m + 1] = 1 / (4 * m)
        if (flat) kd = J(2 * m + 1, 1, 1 / (2 * m + 1))
        kc = J(rows(kern) + 2 * m, 1, 0)
        for (i = 1; i <= rows(kern); i++) kc[|i \ i + 2 * m|] = kc[|i \ i + 2 * m|] + kern[i] * kd
        kern = kc
    }
    Lh = 1 / sum(kern :^ 2)
    M = (rows(kern) - 1) / 2
    sm = J(N, 1, 0)
    for (i = 1; i <= N; i++) {
        for (j = -M; j <= M; j++) sm[i] = sm[i] + kern[j + M + 1] * pg[mod(i - 1 - j, N) + 1]
    }
    df = 2 * Lh / (u4 / u2^2) * (n0 / N)
    return(sm[|2 \ K + 1|] / u2)
}

void tsa_spec(string scalar var, string scalar spans, real scalar taper,
             real scalar detrend, real scalar fast, real scalar xfreq, | real scalar flat)
{
    real scalar df
    real rowvector sp
    if (args() < 7) flat = 0
    sp = strlen(spans) ? strtoreal(tokens(spans)) : J(1, 0, .)
    st_matrix("S", tsa_mvspec(st_data(., var), sp, taper, detrend, fast, xfreq, df, flat)')
    st_numscalar("df", df)
}
end

capture program drop pspec
program define pspec
    * pspec var, id() [spans() taper() nodetrend demean nofast xfreq() prefix()
    * scale() noexport daniell]: terms <prefix>1..<prefix>K = scale * spectrum, then df
    * when prefix is s; the spectrum is left in matrix S, its df in scalar df
    syntax varname, id(string) [spans(numlist) taper(real 0) noDETrend DEMEAN ///
        noFAST xfreq(real 1) prefix(string) scale(real 1) noEXPort DANiell]
    if "`prefix'" == "" local prefix s
    local dt = cond("`demean'" != "", 2, "`detrend'" == "")
    mata: tsa_spec("`varlist'", "`spans'", `taper', `dt', "`fast'" == "", `xfreq', "`daniell'" != "")
    if "`export'" != "" exit
    forvalues k = 1/`=colsof(S)' {
        file write pfile "`id',`prefix'`k'," %21.0g (`scale' * S[1,`k']) ",0" _n
    }
    if "`prefix'" == "s" file write pfile "`id',df," %21.0g (df) ",0" _n
end


* ---- book-local additions (Cryer and Chan) ------------------------------
capture program drop ppgram
program define ppgram
    * ppgram var, id(): TSA's periodogram(): twice spec.pgram with taper 0,
    * no detrending, the mean removed; the value at frequency 1/2 (n even)
    * is not doubled. Terms P1..PK.
    syntax varname, id(string)
    pspec `varlist', id(`id') nodetrend demean noexport
    local K = colsof(S)
    local N = 2 * `K'
    quietly count if !missing(`varlist')
    local even = mod(r(N), 2) == 0
    forvalues k = 1/`K' {
        local f = cond(`k' == `K' & `even', 1, 2)
        file write pfile "`id',P`k'," %21.0g (`f' * S[1,`k']) ",0" _n
    }
end

mata:
/* R's spec.ar for a given order: Yule-Walker coefficients from the sample
   autocovariances (divisor n, mean removed), var.pred = c0 prod(1 - pacf^2)
   n / (n - p - 1), and var.pred / |1 - sum_k a_k exp(-2 pi i f k)|^2 on
   nf frequencies from 0 to 1/2. */
real rowvector tsa_arspec(real colvector x0, real scalar p, real scalar nf)
{
    real scalar n, c0, j, k, vp
    real colvector x, g, phi, f
    real matrix R
    real rowvector out
    complex colvector tr
    n = rows(x0)
    x = x0 :- mean(x0)
    g = J(p + 1, 1, .)
    for (j = 0; j <= p; j++) g[j + 1] = sum(x[|1 \ n - j|] :* x[|1 + j \ n|]) / n
    c0 = g[1]
    R = J(p, p, .)
    for (j = 1; j <= p; j++) for (k = 1; k <= p; k++) R[j, k] = g[abs(j - k) + 1]
    phi = lusolve(R, g[|2 \ p + 1|])
    vp = c0 - g[|2 \ p + 1|]' * phi
    vp = vp * n / (n - p - 1)
    f = (0::nf - 1) * (0.5 / (nf - 1))
    out = J(1, nf, .)
    for (j = 1; j <= nf; j++) {
        tr = 1 - sum(phi :* exp(-2 * pi() * f[j] * (1::p) * 1i))
        out[j] = vp / abs(tr)^2
    }
    return(out)
}
end

capture program drop parspec
program define parspec
    * parspec var, id() order(#) [nfreq(500)]: AR spectrum, terms a1..a<nfreq>
    syntax varname, id(string) order(integer) [nfreq(integer 500)]
    mata: st_matrix("A", tsa_arspec(st_data(., "`varlist'"), `order', `nfreq'))
    forvalues k = 1/`nfreq' {
        file write pfile "`id',a`k'," %21.0g (A[1,`k']) ",0" _n
    }
end
