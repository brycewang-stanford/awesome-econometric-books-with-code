* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 2 -- correlation and stationary time series (ch02.do). The simulated
* draws are written by ch02_correlation.py (run it first).
clear all
do tsda_setup.do
parity_open ch02

* Example 2.27 -- the SOI autocorrelations
tsload soirec
pacf ex2_27_acf soi 6

* Example 2.33 -- ACFs of soi and rec, CCF soi x rec
pacf ex2_33_soi soi 48
pacf ex2_33_rec rec 48
pccf ex2_33_ccf soi rec 48

* Large-sample ACF: 1000 gamma(4) samples of 100, ACF at lags 1..20
simload sec2_1_gamma
mata:
    X = colshape(st_data(., "x"), 100)'
    A = J(20, cols(X), .)
    for (j = 1; j <= cols(X); j++) {
        z = X[., j] :- mean(X[., j])
        c0 = z' * z
        for (h = 1; h <= 20; h++) A[h, j] = (z[(h+1)..100]' * z[1..(100-h)]) / c0
    }
    a = vec(A)
    st_numscalar("m", mean(a))
    st_numscalar("s", sqrt(variance(a)))
end
pnum sec2_1_large_sample mean scalar(m) sd scalar(s)

* Example 2.29 -- moving average of coin tosses, n = 10 and n = 100
simload ex2_29
pacf ex2_29_y100 y 4
keep in 1/10
pacf ex2_29_y10 y 4

* Example 2.32 -- ccf2(y, x): x leads y by five periods
simload ex2_32
pccf ex2_32_ccf y x 20

* Example 2.34 -- CCF of two trending series, raw and with Y detrended
simload ex2_34
pccf ex2_34_ccf X Y 26
regress Y t
predict double Yd, residuals
pccf ex2_34_detrend X Yd 26

parity_close
