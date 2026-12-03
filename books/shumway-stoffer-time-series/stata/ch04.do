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

* Example 4.21 -- earthquake and explosion, standardized, 40 per second
foreach s in EQ5 EXP6 {
    ssload `s'
    quietly summarize `s'
    generate double z = (`s' - r(mean)) / r(sd)
    pspec z, id(ex4_21_`=lower("`s'")') xfreq(40) spans(21 21) taper(.1)
}

* Example 4.28 -- recruitment on its lag and SOI five months back, AR(1) errors
ssload soirec
generate double RL1 = L.rec
generate double SL5 = L5.soi
regress rec RL1 SL5
pex ex4_28_ols
arima rec RL1 SL5, ar(1) $tight
parima ex4_28

parity_close
