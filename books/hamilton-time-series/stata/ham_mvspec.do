* ham_mvspec.do -- pspec: R's spec.pgram (as spectrum() calls it) in Mata, copied
* from books/shumway-stoffer-time-series/stata/ss_mvspec.do. Linear detrending
* (or demeaning), split cosine taper, zero padding to a length with no prime
* factor above 5, |DFT|^2 / (n xfreq), frequency 0 replaced by the mean of its
* neighbours, modified Daniell smoothing applied circularly. Used by ch06.do.
mata:
real scalar ss_nextn(real scalar n)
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
real colvector ss_mvspec(real colvector x0, real rowvector spans, real scalar taper,
                         real scalar detrend, real scalar fast, real scalar xfreq,
                         real scalar df)
{
    real scalar n0, N, m, K, j, k, i, M, u2, u4, Lh
    real colvector x, w, I, pg, kern, kd, kc, sm
    real matrix X, A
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
    N = fast ? ss_nextn(n0) : n0
    if (N > n0) x = x \ J(N - n0, 1, 0)
    /* |DFT|^2 / (n0 xfreq) at k = 0..floor(N/2), mirrored to k = 0..N-1 */
    K = floor(N / 2)
    A = (2 * pi() / N) * ((0::N - 1) * (0..K))
    I = (((x' * cos(A)) :^ 2 + (x' * sin(A)) :^ 2) / (n0 * xfreq))'
    pg = J(N, 1, .)
    for (k = 0; k < N; k++) pg[k + 1] = I[min((k, N - k)) + 1]
    pg[1] = 0.5 * (pg[2] + pg[N])
    /* modified Daniell kernels, applied circularly */
    kern = 1
    for (j = 1; j <= cols(spans); j++) {
        m = floor(spans[j] / 2)
        kd = J(2 * m + 1, 1, 1 / (2 * m))
        kd[1] = kd[2 * m + 1] = 1 / (4 * m)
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

void ss_spec(string scalar var, string scalar spans, real scalar taper,
             real scalar detrend, real scalar fast, real scalar xfreq)
{
    real scalar df
    real rowvector sp
    sp = strlen(spans) ? strtoreal(tokens(spans)) : J(1, 0, .)
    st_matrix("S", ss_mvspec(st_data(., var), sp, taper, detrend, fast, xfreq, df)')
    st_numscalar("df", df)
}
end

capture program drop pspec
program define pspec
    * pspec var, id() [spans() taper() nodetrend demean nofast xfreq() prefix()
    * scale() noexport]: terms <prefix>1..<prefix>K = scale * spectrum, then df
    * when prefix is s; the spectrum is left in matrix S, its df in scalar df
    syntax varname, id(string) [spans(numlist) taper(real 0) noDETrend DEMEAN ///
        noFAST xfreq(real 1) prefix(string) scale(real 1) noEXPort]
    if "`prefix'" == "" local prefix s
    local dt = cond("`demean'" != "", 2, "`detrend'" == "")
    mata: ss_spec("`varlist'", "`spans'", `taper', `dt', "`fast'" == "", `xfreq')
    if "`export'" != "" exit
    forvalues k = 1/`=colsof(S)' {
        file write pfile "`id',`prefix'`k'," %21.0g (`scale' * S[1,`k']) ",0" _n
    }
    if "`prefix'" == "s" file write pfile "`id',df," %21.0g (df) ",0" _n
end

