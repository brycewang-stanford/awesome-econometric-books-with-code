* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 3 --
* filtering: filter-1.do, filter-3.do, filter-4.do (filter-2.do is graphs).
* The 3RSSH smoother is run but not exported.
clear all
do bk_setup.do
parity_open ch03

capture program drop pseries
program define pseries
    args id v step
    if "`step'" == "" local step 1
    forvalues i = 1(`step')`=_N' {
        pnum `id' t`i' `v'[`i']
    }
end

* 3.1  filter-1.do
use "$ITSUS_DATA/monthly", clear
keep date payroll unrate
generate Dpayroll = payroll - payroll[_n-1]
generate Dunrate = unrate - unrate[_n-1]
keep if year(dofm(date))>1949
keep if Dpayroll!=. & Dunrate!=.
tsset
correlate Dunrate Dpayroll
local r = r(rho)
generate byte agree = sign(Dunrate)!=sign(Dpayroll)
tabulate agree
quietly summarize agree
pnum sec3_1_filter corr `r' agree r(mean) N r(N)

* 3.2  filter-3.do (on the shipped trend, cycle and ted datasets)
use "$ITSUS_DATA/trend", clear
tsset month
foreach s in h 3 3h h3 9 {
    tssmooth nl S`s' = rawtrend, smoother(`s')
    pseries sec3_2_trend_`s' S`s'
}
use "$ITSUS_DATA/cycle", clear
tsset month
foreach s in 3 3h 9 3e {
    tssmooth nl S`s' = rawcycle, smoother(`s')
    pseries sec3_2_cycle_`s' S`s'
}
use "$ITSUS_DATA/daily", clear
generate ted = 100*(libor3m - otr3m)
keep if !missing(ted)
summarize ted
pnum sec3_2_ted mean r(mean) sd r(sd) N r(N) max r(max)
generate n = _n
tsset n, generic
tssmooth nl smooth = ted, smoother(3rssh)
tssmooth nl S3h = ted, smoother(3h)
generate R3h = S3h - ted
quietly summarize S3h
pnum sec3_2_ted_3h mean r(mean) sd r(sd) min r(min) max r(max)
quietly summarize R3h
pnum sec3_2_ted_3h r_sd r(sd) r_min r(min) r_max r(max)

* 3.3  filter-4.do
use "$ITSUS_DATA/trend", clear
tsset month
tssmooth nl NLh = rawtrend, smoother(h)
tssmooth ma MAh = rawtrend, weights(1 <2> 1)
compare NLh MAh
pseries sec3_3_nlh NLh
pseries sec3_3_mah MAh
tssmooth nl NLhe = rawtrend, smoother(he)
pseries sec3_3_nlhe NLhe
use "$ITSUS_DATA/cycle", clear
tsset month
* tssmooth's own search stops short of the minimum: tsspolish.ado carries it on
tssmooth exponential default = rawcycle
tsspolish rawcycle, method(exponential) start(`r(alpha)')
local best `r(parms)'
drop default
tssmooth exponential default = rawcycle, parms(`best')
psc sec3_3_cycle_default_alpha r(alpha)
pseries sec3_3_cycle_default default
tssmooth exponential ewma = rawcycle, parm(0.3) s0(0.26)
pseries sec3_3_cycle_ewma ewma
use "$ITSUS_DATA/ted", clear
generate int newdate = _n
tsset newdate, daily
tssmooth dexponential dewma = ted
psc sec3_3_ted_dewma_alpha r(alpha)
quietly summarize dewma
pnum sec3_3_ted_dewma mean r(mean) sd r(sd) first dewma[1] last dewma[_N]
use "$ITSUS_DATA/quarterly", clear
tsset
keep if !missing(gdp)
tssmooth hwinters hw = gdp, parms(0.7 0.5) samp0(10)
pseries sec3_3_gdp_hw hw 10
tssmooth exponential ewma = gdp
tsspolish gdp, method(exponential) start(`r(alpha)')
local best `r(parms)'
drop ewma
tssmooth exponential ewma = gdp, parms(`best')
psc sec3_3_gdp_ewma_alpha r(alpha)
generate lgdp = log(gdp)
tssmooth hwinters lhw = lgdp, samp0(10) tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12) iterate(1000)
pnum sec3_3_lgdp_hw_parms a r(alpha) b r(beta)
pseries sec3_3_lgdp_hw lhw 10
tssmooth exponential lewma = lgdp
tsspolish lgdp, method(exponential) start(`r(alpha)')
local best `r(parms)'
drop lewma
tssmooth exponential lewma = lgdp, parms(`best')
psc sec3_3_lgdp_ewma_alpha r(alpha)

parity_close
