* FPP, the Pythonic Way -- Chapter 2, time series graphics (ch02.do).
* Run ch02_graphics.py first (it writes the series to the cache).
clear all
do fp_setup.do
parity_open ch02

* Working with time series data frames -- the A10 total cost
fpload ch02_a10
forvalues j = 1/`=_N' {
    pnum sec2_1_a10_total m`j' TotalC[`j']
}

* 2.8 Autocorrelation -- beer since 2000
fpload ch02_beer
pacf sec2_8_beer_acf y 16

* Trend and seasonality -- antidiabetic drug sales (rounded cost, $m)
fpload ch02_a10
pacf sec2_8_a10_acf Cost 48

* 2.9 White noise
fpload ch02_wn
pacf sec2_9_wn_acf y 16

parity_close
