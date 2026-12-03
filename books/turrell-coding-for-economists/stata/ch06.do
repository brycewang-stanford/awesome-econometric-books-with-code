* Coding for Economists -- time series (ch06.do).
clear all
do tc_setup.do
parity_open ch06

* cross-correlation of sunspots and log lynx, 1821-1934
import delimited using "$tc/sunspot.year.csv", varnames(1) asdouble clear
rename value spots
keep time spots
tempfile s
save `s'
import delimited using "$tc/lynx.csv", varnames(1) asdouble clear
keep time value
merge 1:1 time using `s', keep(match) nogenerate
gen llynx = ln(value)
tsset time
xcorr spots llynx, lags(17) generate(cc) nodraw
* Stata's lag k is corr(spots[t], llynx[t+k]); the book's and sp.xcorr's lag k
* is corr(spots[t+k], llynx[t]), Stata's lag -k: export by the book's lag
gen lag = -(_n - 18) if _n <= 35
sort lag
pvar sec6_1_ccf cc if !missing(lag), prefix(lag)

* Box-Cox lambda of 1,000 exponential draws
import delimited using "$tc/ts_draws.csv", varnames(1) asdouble clear
boxcox v, model(lhsonly)
psc sec6_2_boxcox _b[/theta]

* default premium BAA - AAA
import delimited using "$tc/default.csv", varnames(1) asdouble clear
gen t = _n
tsset t
gen y = baa - aaa
* ADF, constant, lags by AIC over 0..22 on the common sample
local maxlag = floor(12*(_N/100)^0.25)
local best = .
local bestaic = .
forvalues p = 0/`maxlag' {
    if `p' == 0 quietly regress D.y L.y if t > `maxlag' + 1
    else quietly regress D.y L.y L(1/`p')D.y if t > `maxlag' + 1
    local aic = -2*e(ll) + 2*(e(df_m) + 1)
    if `aic' < `bestaic' {
        local bestaic = `aic'
        local best = `p'
    }
}
dfuller y, lags(`best')
pnum sec6_3_adf stat r(Zt) p r(p) lags `best'
dfuller y, trend lags(5)
pnum sec6_4_adf_ct stat r(Zt) p r(p)
regress D.y L.y L(1/5)D.y t
pex sec6_4_adf_reg
kpss y, maxlag(7) notrend
pnum sec6_5_kpss stat r(kpss7) lags 7
kpss y, auto notrend

* classical decomposition of log new COVID-19 cases, period 7
import delimited using "$tc/covid_us.csv", varnames(1) asdouble clear
gen d = date(date, "YMD")
format d %td
tsset d
gen new = D.cases
keep if inrange(d, td(1apr2020), td(1feb2021))
gen y = ln(new)
tsset d
tssmooth ma trend = y, window(3 1 3)
replace trend = . if _n <= 3 | _n > _N - 3
gen detr = y - trend
gen day = mod(_n - 1, 7)
bysort day: egen sbar = mean(detr)
sort d
quietly summarize sbar if _n <= 7
gen seas = sbar - r(mean)
pvar sec6_6_seasonal seas if _n <= 7, prefix(day)
pvar sec6_6_trend trend, prefix(t)

* unobserved components: smooth trend, stochastic seasonal of period 7
ucm y, model(strend) seasonal(7)
matrix b = e(b)
matrix V = e(V)
local names var_slope var_seasonal var_irregular
forvalues j = 1/3 {
    local nm : word `j' of `names'
    file write pfile "sec6_8_ucm,`nm'," %21.0g (b[1, `j']) "," %21.0g (sqrt(V[`j', `j'])) _n
}
psc sec6_8_ucm_loglik e(ll)

* Granger causality: realcons -> realgdp, one lag
import delimited using "$tc/macrodata.csv", varnames(1) asdouble clear
gen t = _n
tsset t
gen g_gdp = realgdp/L.realgdp - 1
gen g_cons = realcons/L.realcons - 1
* the book's F test: the VAR equation with variance on T - m df (= regress + test)
quietly var g_gdp g_cons, lags(1) small dfk
vargranger
matrix G = r(gstats)
pnum sec6_7_granger_f F G[1,1] p Ftail(G[1,2],G[1,3],G[1,1])
* Stata's default var (divisor T): Wald chi2, and with small the F = W/q
quietly var g_gdp g_cons, lags(1)
vargranger
matrix G = r(gstats)
pnum sec6_7_granger_wald chi2 G[1,1] p G[1,3]
quietly var g_gdp g_cons, lags(1) small
vargranger
matrix G = r(gstats)
pnum sec6_7_granger_small F G[1,1] p Ftail(G[1,2],G[1,3],G[1,1])
regress g_gdp L.g_gdp L.g_cons
test L.g_cons

parity_close
