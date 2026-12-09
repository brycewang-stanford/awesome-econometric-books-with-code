* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 6 -- spectral analysis and filtering (ch06.do). The draw of Example
* 6.2 is written by ch06_spectral.py (run it first). Stata's pergram neither
* detrends nor pads, so pspec (tsda_mvspec.do) ports astsa's mvspec to Mata.
clear all
do tsda_setup.do
do tsda_mvspec.do
parity_open ch06

* Example 6.2 -- regression of seven numbers on three sinusoids (exact fit)
simload ex6_2
forvalues k = 1/3 {
    generate double c`k' = cos(2*_pi*t*`k'/7)
    generate double s`k' = sin(2*_pi*t*`k'/7)
}
regress x c1 s1 c2 s2 c3 s3
pnum ex6_2 c1 _b[c1] s1 _b[s1] c2 _b[c2] s2 _b[s2] c3 _b[c3] s3 _b[s3] b0 _b[_cons]

* Example 6.4 -- the scaled periodogram (4/n) I(j/n) of the Example 6.1 series
clear
set obs 100
generate t = _n
generate double x = 2*cos(2*_pi*t*6/100) + 3*sin(2*_pi*t*6/100) ///
    + 4*cos(2*_pi*t*10/100) + 5*sin(2*_pi*t*10/100) ///
    + 6*cos(2*_pi*t*40/100) + 7*sin(2*_pi*t*40/100)
pspec x, id(ex6_4) nodetrend nofast prefix(P) scale(`=4/100')

* Example 6.5 -- periodograms of six fMRI series (mvspec defaults)
tsload fmri1
foreach v in cort3 cort4 thal1 thal2 cere1 cere2 {
    pspec `v', id(ex6_5_`v')
}

* Examples 6.7, 6.9 and 6.10 -- ARMA spectra (arma.spec): psdensity after arima
* with the coefficients fixed by constraints, 500 frequencies (parmaw.ado)
parmaw ex6_7_wn, lags(500) what(spec)
parmaw ex6_9_ma, ma(.5) lags(500) what(spec)
parmaw ex6_10_ar, ar(1 -.9) lags(500) what(spec)

parity_close
