* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 7 --
* volatility: garch-1.do, garch-2.do, garch-3.do.
clear all
do bk_setup.do
parity_open ch07

global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000) vce(opg)
* nrtolerance(1e-12) cannot be met for the MA and ARMA means (Stata backs up
* until iterate()); 1e-7 reaches the same maximum. EGARCH starts with BHHH.
global tight7 technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(opg)
global etight technique(bhhh 20 nr 300) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(600) difficult vce(opg)

capture program drop parima
program define parima
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`e'" == "sigma" local nm sig
        else if "`e'" == "ARMA" local nm = subinstr("`nm'", ".", "_", .)
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* arch estimates named mu, arK, maK, alphaK, betaK, thetaK (earch),
* gammaK (earch_a), omega
capture program drop parch
program define parch
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        local lag = cond(substr("`nm'",1,2)=="L.", "1", substr("`nm'",2,strpos("`nm'",".")-2))
        local base = substr("`nm'", strpos("`nm'",".")+1, .)
        if "`e'" == "ARCH" & "`nm'" == "_cons" local t omega
        else if "`e'" == "ARCH" & "`base'" == "arch" local t alpha`lag'
        else if "`e'" == "ARCH" & "`base'" == "garch" local t beta`lag'
        else if "`e'" == "ARCH" & "`base'" == "egarch" local t beta`lag'
        else if "`e'" == "ARCH" & "`base'" == "earch" local t theta`lag'
        else if "`e'" == "ARCH" & "`base'" == "earch_a" local t gamma`lag'
        else if "`e'" == "GARCH" local t beta`lag'
        else if "`e'" == "ARMA" local t `base'`lag'
        else local t mu
        file write pfile "`id',`t'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

capture program drop parchlm
program define parchlm
    args id
    matrix C = r(arch)
    matrix P = r(p)
    forvalues k = 1/`=colsof(C)' {
        pnum `id' chi2_`k' C[1,`k'] p_`k' P[1,`k']
    }
end

* 7.1  garch-1.do
use "$ITSUS_DATA/daily", clear
generate ted = 100*(libor3m - otr3m)
keep if !missing(ted)
tsset
generate year = year(date)
generate dted = D.ted
psum sec7_1_dted dted
levelsof year, local(years)
foreach y of local years {
    quietly summarize dted if year == `y'
    if r(N) > 1 pnum sec7_1_sddted y`y' r(sd)
}
use "$ITSUS_DATA/quarterly", clear
tsset
generate lrgdp = log(gdp2005)
generate growth = 400*(lrgdp - L.lrgdp)
generate year = year(dofq(date))
generate int decade = 10 * int(year/10)
generate int quint = cond(year-decade<5,decade,decade+5)
levelsof year, local(years)
foreach y of local years {
    quietly summarize growth if year == `y'
    if r(N) > 1 pnum sec7_1_sdgrowth y`y' r(sd)
}
levelsof quint, local(qs)
foreach y of local qs {
    quietly summarize growth if quint == `y'
    if r(N) > 1 pnum sec7_1_qsdgrowth q`y' r(sd)
}

* 7.2  garch-2.do
use "$ITSUS_DATA/quarterly", clear
tsset
generate lrgdp = log(gdp2005)
generate growth = 400*(lrgdp - L.lrgdp)
arima growth, ar(1) $tight
parima sec7_2_arima_ar1
regress L(0/1).growth
pex sec7_2_ols
psc sec7_2_mean _b[_cons]/(1 - _b[L1.growth])
estat archlm, lags(1 2 3 4)
parchlm sec7_2_archlm
arch growth, ar(1) arch(1) $tight
parch sec7_2_arch1
arch growth, ar(1) arch(1 2) $tight
parch sec7_2_arch2
arch growth, ar(1) arch(1 2 3) $tight
parch sec7_2_arch3
arima growth, ma(1 2) $tight
parima sec7_2_arima_ma2
arch growth, ma(1 2) arch(1) $tight7
parch sec7_2_ma2_arch1
arch growth, ma(1 2) arch(1 2) $tight7
parch sec7_2_ma2_arch2
arch growth, ma(1 2) arch(1 2 3) $tight7
parch sec7_2_ma2_arch3
arch growth, ar(1) arch(1 2) $tight
predict variance, variance
quietly summarize variance
local mean = r(mean)
local max = r(max)
local first = .
forvalues i = 1/`=_N' {
    if missing(`first') & !missing(variance[`i']) & !missing(growth[`i']) local first = `i'
}
pnum sec7_2_variance first variance[`first'] second variance[`first'+1] mean `mean' max `max' last variance[_N]

* 7.3  garch-3.do
use "$ITSUS_DATA/monthly", clear
tsset
drop if date<tm(1960m1)
generate lcpi = log(cpi)
generate inflation = 1200*D.lcpi
regress L(0/8)D.lcpi
pex sec7_3_ols
estat archlm, lags(1,2,3,4)
parchlm sec7_3_archlm
arima inflation, arima(2,0,1) $tight
parima sec7_3_arma21
arch inflation, arima(2,0,1) arch(1 2 3) $tight7
parch sec7_3_arch3
predict avar, variance
arch inflation, arima(2,0,1) arch(1) garch(1) $tight7
parch sec7_3_garch11
predict gvar, variance
arch inflation, arima(2,0,1) arch(1 2) garch(1) $tight7
parch sec7_3_garch21
arch inflation, arima(2,0,1) arch(1) garch(1 2) $tight7
parch sec7_3_garch12
correlate gvar avar
pnum sec7_3_corr r r(rho)
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch inflation, arima(2,0,1) earch(1 2 3) $etight
parch sec7_3_egarch3
pnum sec7_3_egarch3_ll ll e(ll)
test [ARCH]:L.earch L2.earch L3.earch
pnum sec7_3_egarch3_test chi2 r(chi2) p r(p)
arch inflation, arima(2,0,1) earch(1) egarch(1) $etight
parch sec7_3_egarch11

parity_close
