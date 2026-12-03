* Hansen, Probability and Statistics for Economists, Chapter 11 (ch11.do):
* the numbers behind Figures 11.2 and 11.3.
clear all
do hps_setup.do
parity_open ch11

* Figure 11.2
cpsload
keep if race == 1 & marital <= 2 & female == 0 & experience == 20
quietly summarize wage
local m = r(mean)
local s = r(sd)
local v = r(Var)
quietly summarize lwage
local m2 = r(mean)
local v2 = r(Var)
local alpha = `m'^2/`v'
local beta = `v'/`m'
gen double dev4 = (wage - `m')^4
quietly summarize dev4
local mu4 = r(mean)
local v2t = `mu4'*`v'/(2*`mu4' - 3*`v'^2)
local r = (4*`mu4' - 6*`v'^2)/(`mu4' - 3*`v'^2)
local r1 = (`r' + 1)/2
local j = 0
forvalues x = 10(10)80 {
    local ++j
    pnum ex11_2_normal f`j' normalden(`x',`m',`s')
    pnum ex11_2_gamma f`j' exp((`alpha'-1)*ln(`x')-`x'/`beta'-lngamma(`alpha')-`alpha'*ln(`beta'))
    pnum ex11_2_lognormal f`j' exp(-((ln(`x')-`m2')^2)/2/`v2')/`x'/sqrt(2*_pi*`v2')
    pnum ex11_2_t f`j' exp(-`r1'*ln((`x'-`m')^2/`r'/`v2t'+1)+lngamma(`r1')-lngamma(`r'/2))/sqrt(`r'*_pi*`v2t')
}

* Figure 11.3
cpsload
keep if race == 2 & marital <= 2 & female == 1 & experience == 12
sort wage
forvalues i = 1/`=_N' {
    pnum ex11_3_order w`i' wage[`i']
}
local j = 0
foreach p in 0.1 0.25 0.5 0.75 0.9 {
    local ++j
    pq7 wage `p'
    pnum ex11_3_quantiles q`j' r(q)
}

parity_close
