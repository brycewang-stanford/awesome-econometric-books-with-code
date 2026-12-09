* ss_mvspec.do -- pspec: astsa's mvspec (R's spec.pgram) in Mata (book-local).
* Linear detrending (or demeaning), split cosine taper, zero padding to a
* length with no prime factor above 5, |DFT|^2 / (n xfreq), frequency 0
* replaced by the mean of its neighbours, modified Daniell smoothing applied
* circularly (flat Daniell weights with the flat option). Used by ch04.do and ch05.do.
* ss_coh: the squared coherence of two series with a flat Daniell kernel.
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
                         real scalar df, | real scalar flat)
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
        if (flat == 1) kd = J(2 * m + 1, 1, 1 / (2 * m + 1))
        else {
            kd = J(2 * m + 1, 1, 1 / (2 * m))
            kd[1] = kd[2 * m + 1] = 1 / (4 * m)
        }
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

/* the squared coherence of mvspec(cbind(x, y), kernel=kernel("daniell", m)):
   both series detrended (a line), tapered and padded as in ss_mvspec; the two
   periodograms and the cross-periodogram d_x conj(d_y) / (n xfreq), frequency
   0 replaced by the mean of its neighbours, smoothed circularly with m-point
   flat Daniell weights 1 / (2m + 1); |f_xy|^2 / (f_x f_y) at k = 1..floor(N/2) */
real colvector ss_mvcoh(real colvector x0, real colvector y0, real scalar mh,
                        real scalar taper, real scalar fast, real scalar df)
{
    real scalar n0, N, m, K, k, i, j, v
    real colvector w, kern, s
    real matrix Z, X, A, C, S, P, SM
    n0 = rows(x0)
    Z = (x0, y0)
    X = J(n0, 1, 1), (1::n0)
    for (v = 1; v <= 2; v++) Z[., v] = Z[., v] - X * qrsolve(X, Z[., v])
    m = floor(n0 * taper)
    if (m > 0) {
        w = 0.5 * (1 :- cos(pi() * (2 * (1::m) :- 1) / (2 * m)))
        Z[|1, 1 \ m, 2|] = Z[|1, 1 \ m, 2|] :* w
        Z[|n0 - m + 1, 1 \ n0, 2|] = Z[|n0 - m + 1, 1 \ n0, 2|] :* w[m::1]
    }
    N = fast ? ss_nextn(n0) : n0
    if (N > n0) Z = Z \ J(N - n0, 2, 0)
    A = (2 * pi() / N) * ((0::N - 1) * (0::N - 1)')
    C = cos(A) * Z
    S = -sin(A) * Z
    /* columns: I_xx, I_yy, Re I_xy, Im I_xy */
    P = (C[., 1] :^ 2 + S[., 1] :^ 2, C[., 2] :^ 2 + S[., 2] :^ 2,
         C[., 1] :* C[., 2] + S[., 1] :* S[., 2], S[., 1] :* C[., 2] - C[., 1] :* S[., 2]) / n0
    P[1, .] = 0.5 * (P[2, .] + P[N, .])
    kern = J(2 * mh + 1, 1, 1 / (2 * mh + 1))
    SM = J(N, 4, 0)
    for (i = 1; i <= N; i++) {
        for (j = -mh; j <= mh; j++) SM[i, .] = SM[i, .] + kern[j + mh + 1] * P[mod(i - 1 - j, N) + 1, .]
    }
    df = 2 / sum(kern :^ 2) * (n0 / N)
    K = floor(N / 2)
    SM = SM[|2, 1 \ K + 1, 4|]
    return((SM[., 3] :^ 2 + SM[., 4] :^ 2) :/ (SM[., 1] :* SM[., 2]))
}

void ss_coh(string scalar xv, string scalar yv, real scalar mh, real scalar taper, real scalar fast)
{
    real scalar df
    st_matrix("COH", ss_mvcoh(st_data(., xv), st_data(., yv), mh, taper, fast, df)')
    st_numscalar("df", df)
}

void ss_spec(string scalar var, string scalar spans, real scalar taper,
             real scalar detrend, real scalar fast, real scalar xfreq, real scalar flat)
{
    real scalar df
    real rowvector sp
    sp = strlen(spans) ? strtoreal(tokens(spans)) : J(1, 0, .)
    st_matrix("S", ss_mvspec(st_data(., var), sp, taper, detrend, fast, xfreq, df, flat)')
    st_numscalar("df", df)
}
end

capture program drop pspec
program define pspec
    * pspec var, id() [spans() taper() nodetrend demean nofast xfreq() prefix()
    * scale() noexport flat]: terms <prefix>1..<prefix>K = scale * spectrum, then df
    * when prefix is s; the spectrum is left in matrix S, its df in scalar df;
    * flat: equal (Daniell) weights instead of modified Daniell ones
    syntax varname, id(string) [spans(numlist) taper(real 0) noDETrend DEMEAN ///
        noFAST xfreq(real 1) prefix(string) scale(real 1) noEXPort FLAT]
    if "`prefix'" == "" local prefix s
    local dt = cond("`demean'" != "", 2, "`detrend'" == "")
    mata: ss_spec("`varlist'", "`spans'", `taper', `dt', "`fast'" == "", `xfreq', "`flat'" != "")
    if "`export'" != "" exit
    forvalues k = 1/`=colsof(S)' {
        file write pfile "`id',`prefix'`k'," %21.0g (`scale' * S[1,`k']) ",0" _n
    }
    if "`prefix'" == "s" file write pfile "`id',df," %21.0g (df) ",0" _n
end

