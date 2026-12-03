* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 7 (ch07.do).
clear all
do ts_setup.do
parity_open ch07

capture program drop prm
program define prm
    * prm <id> <mu> <sigma> [nu]: the book's RMeasure, VaR and ES at 95% and 99%
    args id mu s nu
    foreach p in 0.95 0.99 {
        local k = round(`p'*100)
        if "`nu'" == "" {
            local q = invnormal(`p')
            pnum `id' VaR`k' `mu'+`q'*`s' ES`k' `mu'+normalden(`q')*`s'/(1-`p')
        }
        else {
            local c = sqrt((`nu'-2)/`nu')
            local q = invt(`nu',`p')*`c'
            local d = tden(`nu',`q'/`c')/`c'
            pnum `id' VaR`k' `mu'+`q'*`s' ES`k' `mu'+`s'*`d'/(1-`p')*((`nu'-2)+`q'^2)/(`nu'-1)
        }
    }
end

import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double xt = -ln(return+1)
gen t = _n
tsset t
local T = _N

* 7.4 empirical quantiles (R type 7) and expected shortfall
sort xt
foreach p in 0.9 0.95 0.99 0.999 {
    local h = (`T'-1)*`p' + 1
    local lo = floor(`h')
    local q = xt[`lo'] + (`h'-`lo')*(xt[`lo'+1]-xt[`lo'])
    local k = subinstr("`p'", "0.", "", 1)
    if "`k'" == "9" local k 90
    pnum sec7_4_quantiles q`k' `q'
}
quietly summarize xt in 2390/2515
pnum sec7_4_quantiles es95 r(mean)
sort t

* 7.3 GARCH(1,1), normal: forecasts and risk measures
arch xt, arch(1) garch(1) $tight
parch sec7_3_garch
local mu = _b[_cons]
tsappend, add(15)
predict double h, variance dynamic(`=`T'+1')
pnum sec7_3_forecast sd1 sqrt(h[`T'+1]) sd2 sqrt(h[`T'+2]) sd3 sqrt(h[`T'+3])
prm sec7_3_risk `mu' sqrt(h[`T'+1])
pnum sec7_3_var_sp VaR95 `mu'+invnormal(0.95)*sqrt(h[`T'+1]) VaR99 `mu'+invnormal(0.99)*sqrt(h[`T'+1])
quietly summarize h if t > `T'
local pvar = r(sum)
pnum sec7_3_15day pmean 15*`mu' pvar `pvar' pstd sqrt(`pvar')
prm sec7_3_15day 15*`mu' sqrt(`pvar')
drop h

* standardised Student t
arch xt, arch(1) garch(1) distribution(t) $tight
parch sec7_3_garch_t
local mu = _b[_cons]
local nu = e(tdf)
predict double h, variance dynamic(`=`T'+1')
pnum sec7_3_forecast_t sd1 sqrt(h[`T'+1]) sd2 sqrt(h[`T'+2]) sd3 sqrt(h[`T'+3])
prm sec7_3_risk_t `mu' sqrt(h[`T'+1]) `nu'

* 7.5 quantile regression of the loss on volatility and the VIX
import delimited using "$csv/d-ibm-rq.csv", clear asdouble
replace vix = vix/100
qreg nibm vol vix, quantile(0.95)
pex sec7_5_qreg95
qreg nibm vol vix, quantile(0.99)
pex sec7_5_qreg99

parity_close
