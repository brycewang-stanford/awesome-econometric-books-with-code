* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 7 -- spectral estimation (ch07.do). Stata's pergram neither
* detrends, tapers, pads nor smooths, so pspec (tsda_mvspec.do) ports
* astsa's mvspec to Mata.
clear all
do tsda_setup.do
do tsda_mvspec.do
parity_open ch07

tsload soirec
foreach s in soi rec {
    * Example 7.4 -- raw periodograms
    pspec `s', id(ex7_4_`s') xfreq(12)
    * Example 7.5 -- modified Daniell, L = 9
    pspec `s', id(ex7_5_`s') xfreq(12) spans(9)
    * Example 7.7 -- mDaniell(7,7), 10% taper
    pspec `s', id(ex7_7_`s') xfreq(12) spans(7 7) taper(.1)
}

* Example 7.7 -- bandwidth of mDaniell(7,7) in cycles per year:
* sqrt(sum (1/12 + k^2) h_k) xfreq / n_padded (R's bandwidth.kernel)
mata:
    kd = J(7, 1, 1/6); kd[1] = kd[7] = 1/12
    h = J(13, 1, 0)
    for (i = 1; i <= 7; i++) h[|i \ i + 6|] = h[|i \ i + 6|] + kd[i] * kd
    k = (-6::6)
    st_numscalar("bw", sqrt(sum((1/12 :+ k:^2) :* h)) * 12 / 480)
end
pnum ex7_7_bw bandwidth scalar(bw)

* Example 7.8 -- mDaniell(7,7) with no, 20% and 50% taper
pspec soi, id(ex7_8_t0) xfreq(12) spans(7 7)
pspec soi, id(ex7_8_t20) xfreq(12) spans(7 7) taper(.2)
pspec soi, id(ex7_8_t50) xfreq(12) spans(7 7) taper(.5)

* Example 7.11 -- spec.ic: Yule-Walker AR fits of orders 0..46 to the
* detrended SOI by Levinson-Durbin; AIC and BIC choose the order; the AR
* spectrum var.pred / (12 |1 - sum phi_k exp(-2 pi i f k)|^2) at 500 frequencies
regress soi t
predict double xd, residuals
mata:
    x = st_data(., "xd"); n = rows(x); P = 46
    c = J(P + 1, 1, .)
    for (h = 0; h <= P; h++) c[h + 1] = (x[|h + 1 \ n|]' * x[|1 \ n - h|]) / n
    v = J(P + 1, 1, .); v[1] = c[1]
    phi = J(P, P, 0)
    for (p = 1; p <= P; p++) {
        a = c[p + 1]
        for (j = 1; j < p; j++) a = a - phi[p - 1, j] * c[p - j + 1]
        a = a / v[p]
        phi[p, p] = a
        for (j = 1; j < p; j++) phi[p, j] = phi[p - 1, j] - a * phi[p - 1, p - j]
        v[p + 1] = v[p] * (1 - a^2)
    }
    aic = n :* ln(v) :+ 2 :* (0::P)
    bic = aic :- 2 :* (0::P) :+ (0::P) :* ln(n)
    i = w = .
    minindex(aic, 1, i, w); pa = i[1] - 1
    minindex(bic, 1, i, w); pb = i[1] - 1
    st_numscalar("pa", pa); st_numscalar("pb", pb)
    b = phi[pa, (1..pa)]'
    vp = v[pa + 1] * n / (n - pa - 1)
    f = (0::499) :* (0.5 / 499)
    E = 2 * pi() :* (f * (1..pa))
    re = 1 :- cos(E) * b
    im = sin(E) * b
    st_matrix("SAR", (vp :/ (12 :* (re:^2 :+ im:^2)))')
end
pnum ex7_11_order aic scalar(pa) bic scalar(pb)
forvalues k = 1/500 {
    file write pfile "ex7_11_aic,s`k'," %21.0g (SAR[1,`k']) ",0" _n
}

* Example 7.13 -- squared coherence of SOI and Recruitment, kernel("daniell", 9)
* (equal weights on 19 frequencies), no taper, padded (ss_coh in tsda_mvspec.do)
tsload soirec
mata: ss_coh("soi", "rec", 9, 0, 1)
forvalues k = 1/`=colsof(COH)' {
    file write pfile "ex7_13,coh`k'," %21.0g (COH[1,`k']) ",0" _n
}
file write pfile "ex7_13,df," %21.0g (df) ",0" _n

* Example 7.6 -- the sawtooth 100:1 %% 20, frequency 20
clear
set obs 100
generate t = _n
generate double y = mod(101 - t, 20)
pspec y, id(ex7_6) xfreq(20)

parity_close
