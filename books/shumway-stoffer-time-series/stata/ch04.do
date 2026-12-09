* Shumway and Stoffer (5e), Chapter 4 -- spectral analysis (ch04.do).
* Stata's pergram neither detrends, tapers, pads nor smooths, so pspec
* (ss_mvspec.do) is a Mata port of astsa's mvspec (R's spec.pgram).
clear all
do ss_setup.do
parity_open ch04

do ss_mvspec.do

* Example 4.2 -- the scaled periodogram (4/n) I(k/n) of three sinusoids
clear
set obs 100
generate t = _n
generate double x = 2*cos(2*_pi*t*6/100) + 3*sin(2*_pi*t*6/100) ///
    + 4*cos(2*_pi*t*10/100) + 5*sin(2*_pi*t*10/100) ///
    + 6*cos(2*_pi*t*40/100) + 7*sin(2*_pi*t*40/100)
pspec x, id(ex4_2) nodetrend nofast prefix(P) scale(`=4/100')

* Example 4.5 -- the star magnitudes
ssload star
pspec star, id(ex4_5)

* Example 4.12 -- the periodogram of 1, 2, 3, 2, 1
clear
input double x
1
2
3
2
1
end
pspec x, id(ex4_12) nodetrend nofast prefix(I)
quietly summarize x
pnum ex4_12 Izero 5*r(mean)^2

* Example 4.15 -- the SOI periodogram and the interval at 1/4 cycle per year
ssload ENSO
pspec ENSO, id(ex4_15) xfreq(12)
scalar s18 = S[1,18]
pnum ex4_15_ci spec s18 lower 2*s18/invchi2(2,.975) upper 2*s18/invchi2(2,.025)

* Examples 4.18 and 4.19 -- smoothed and tapered
pspec ENSO, id(ex4_18) xfreq(12) spans(7 7)
pspec ENSO, id(ex4_19) xfreq(12) spans(7 7 7) taper(.5)
pspec ENSO, id(ex4_19_notaper) xfreq(12) spans(7 7 7)

* Example 4.16 -- flat Daniell kernel("daniell", 4): nine equal weights
pspec ENSO, id(ex4_16) xfreq(12) spans(9) flat

* Example 4.22 -- spec.ic: Yule-Walker AR fits of orders 0..ceil(.1 n) to the
* detrended SOI by Levinson-Durbin; AIC and BIC choose the order; the AIC
* spectrum var.pred / (12 |1 - sum phi_k exp(-2 pi i f k)|^2) at 500 frequencies
regress ENSO t
predict double xd, residuals
mata:
    x = st_data(., "xd"); n = rows(x); P = ceil(.1 * n)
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
pnum ex4_22_order aic scalar(pa) bic scalar(pb)
forvalues k = 1/500 {
    file write pfile "ex4_22_aic,s`k'," %21.0g (SAR[1,`k']) ",0" _n
}

* Example 4.21 -- earthquake and explosion, standardized, 40 per second
foreach s in EQ5 EXP6 {
    ssload `s'
    quietly summarize `s'
    generate double z = (`s' - r(mean)) / r(sd)
    pspec z, id(ex4_21_`=lower("`s'")') xfreq(40) spans(21 21) taper(.1)
}

* Example 4.25 -- squared coherence of SOI and Recruitment, kernel("daniell", 9)
* (equal weights on 19 frequencies), no taper, padded (ss_coh in ss_mvspec.do)
ssload soirec
mata: ss_coh("soi", "rec", 9, 0, 1)
forvalues k = 1/`=colsof(COH)' {
    file write pfile "ex4_25,coh`k'," %21.0g (COH[1,`k']) ",0" _n
}
file write pfile "ex4_25,df," %21.0g (df) ",0" _n

* Example 4.28 -- recruitment on its lag and SOI five months back, AR(1) errors
ssload soirec
generate double RL1 = L.rec
generate double SL5 = L5.soi
regress rec RL1 SL5
pex ex4_28_ols
arima rec RL1 SL5, ar(1) $tight
parima ex4_28

parity_close
