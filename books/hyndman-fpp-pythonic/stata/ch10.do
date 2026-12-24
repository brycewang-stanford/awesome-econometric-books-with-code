* FPP, the Pythonic Way -- Chapter 10, dynamic regression (ch10.do).
* Run ch10_dynamic_regression.py first (it writes the series to the cache).
* A regression with ARIMA(p,1,q) errors is fitted on the differenced
* outcome and regressors.
clear all
do fp_setup.do
parity_open ch10

* 10.2 US consumption on income, ARIMA(1,0,2) errors
fpload ch10_us_change
fparima Consumption Income, arima(1,0,2)
parima sec10_2_us_change
pic sec10_2_us_change_ic
predict double e, residuals
wntestq e, lags(8)
pnum sec10_2_us_change_lb q r(stat)
drop e
local n = _N
quietly summarize Income
local m = r(mean)
tsappend, add(8)
replace Income = `m' in `=`n'+1'/l
parfc sec10_3_us_change_fc, h(8) last(`n')

* 10.3 Daily electricity demand, Victoria 2014, ARIMA(2,1,2)(2,0,0)_7 errors
fpload ch10_vic
local n = _N
preserve
import delimited using "$csv/ch10_vic_future.csv", clear asdouble case(preserve)
tempfile fut
save `fut'
restore
append using `fut'
replace t = _n
tsset t
* From BHHH's solution Newton-Raphson ends at a non-invertible twin of the
* MA(2) (same likelihood and point forecasts, a root inside the unit
* circle, smaller sigma); Newton-Raphson from arima's own starting values
* reaches the invertible maximum.
arima D.Demand D.Temperature D.Weekday D.Temp2 if t <= `n', arima(2,0,2) sarima(2,0,0,7) ///
    noconstant technique(nr) nrtolerance(1e-12) iterate(100) vce(opg)
* the twin is still non-invertible: flip the MA roots inside the unit
* circle (z -> 1/z, sigma -> sigma/|z|), which leaves the likelihood
* unchanged, and polish from there
matrix b0 = e(b)
mata:
b = st_matrix("b0")
cs = st_matrixcolstripe("b0")
i1 = selectindex(cs[., 1] :== "ARMA" :& cs[., 2] :== "L.ma")
i2 = selectindex(cs[., 1] :== "ARMA" :& cs[., 2] :== "L2.ma")
z = polyroots((1, b[i1], b[i2]))
sc = 1
for (k = 1; k <= cols(z); k++) {
    if (abs(z[k]) < 1) {
        sc = sc / abs(z[k])
        z[k] = 1 / conj(z[k])
    }
}
p = Re((1, -(1 / z[1] + 1 / z[2]), 1 / (z[1] * z[2])))
b[i1] = p[2]
b[i2] = p[3]
b[cols(b)] = b[cols(b)] * sc
st_matrix("b0", b)
end
arima D.Demand D.Temperature D.Weekday D.Temp2 if t <= `n', arima(2,0,2) sarima(2,0,0,7) ///
    noconstant from(b0, copy) technique(nr) nrtolerance(1e-12) iterate(60) vce(opg)
estat aroots, nograph
parima sec10_3_vic
predict double e, residuals
wntestq e if t <= `n', lags(14)
pnum sec10_3_vic_lb q r(stat)
parfc sec10_3_vic_fc, h(14) d(1) s(7) last(`n')

* 10.4 Air passengers: trend with AR(1) errors; ARIMA(0,1,1) with drift
fpload ch10_air
fparima y trend, arima(1,0,0)
parima sec10_4_air_det
local n = _N
tsappend, add(20)
replace trend = _n
parfc sec10_4_air_det_fc, h(20) last(`n')
fpload ch10_air
fparima y, arima(0,1,1)
parima sec10_4_air_stoch
parfc sec10_4_air_stoch_fc, h(20) d(1)

* 10.5 Cafe turnover (log): Fourier K = 1..6 with ARIMA(p,1,q) errors + drift
fpload ch10_cafe
forvalues j = 1/6 {
    gen double s`j' = sin(2 * _pi * `j' * t / 12)
    gen double c`j' = cos(2 * _pi * `j' * t / 12)
}
local orders "1,0,3 4,0,1 2,0,4 5,0,1 0,0,1 0,0,1"
forvalues K = 1/6 {
    local x
    forvalues j = 1/`K' {
        local x `x' D.s`j' D.c`j'
    }
    * sin(2*pi*6t/12) is zero: K = 6 leaves it out
    if `K' == 6 local x : subinstr local x "D.s6 " ""
    local o : word `K' of `orders'
    * K = 3, ARIMA(2,1,4): from its own start (fparima) arima stops at a lower
    * local maximum (log likelihood 408.44), so arimams.ado also starts it
    * from 20 random points; this is not Stata's default run
    if `K' == 3 arimams D.y `x', spec(arima(`o')) starts(20) fit($msfit)
    else fparima D.y `x', arima(`o')
    parima sec10_5_cafe_k`K'
    pic sec10_5_cafe_k`K'_ic
}

* 10.6 Insurance quotes on TV adverts and their first lag, ARIMA(1,0,2) errors
fpload ch10_insurance
drop if missing(TV_1)
replace t = _n
tsset t
fparima Quotes TVadverts TV_1, arima(1,0,2)
parima sec10_6_insurance
local n = _N
local last = TVadverts[_N]
tsappend, add(12)
replace TVadverts = 8 in `=`n'+1'/l
replace TV_1 = cond(_n == `n' + 1, `last', 8) in `=`n'+1'/l
parfc sec10_6_insurance_fc, h(12) last(`n')

parity_close
