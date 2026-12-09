* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 2 -- stationary VAR models (rcommands_ch2.txt).
clear all
do mts_setup.do
parity_open ch02
capture erase ch02_irf.irf

* 2.1 theoretical autocovariances of a VAR(1): vec(G0) = (I - Phi x Phi)^-1 vec(Sigma)
mata:
Phi = (.2, .3 \ -.6, 1.1)
Sig = (1, .8 \ .8, 2)
G = J(3, 1, NULL)
G[1] = &(colshape(lusolve(I(4) - Phi # Phi, vec(Sig)), 2)')
G[2] = &(Phi * (*G[1]))
G[3] = &(Phi * (*G[2]))
for (l = 1; l <= 3; l++) st_matrix("G" + strofreal(l - 1), *G[l])
end
forvalues l = 0/2 {
    pnum ex2_1_gamma g`l'_r1c1 G`l'[1,1] g`l'_r1c2 G`l'[1,2] g`l'_r2c1 G`l'[2,1] g`l'_r2c2 G`l'[2,2]
}

import delimited using "$csv/q-gdp-ukcaus.csv", clear asdouble
foreach v in uk ca us {
    gen double l`v' = ln(`v')
}
gen t = _n
tsset t
foreach v in uk ca us {
    replace `v' = 100*D.l`v'
}
drop in 1
replace t = _n
tsset t

* 2.3 VAR(2): the book's least-squares divisor, then Stata's default
var uk ca us, lags(1/2) dfk
pvar ex2_3_ls uk ca us
var uk ca us, lags(1/2)
pvar ex2_3_var uk ca us
matrix S = e(Sigma)
local T = e(N)
local lnd = ln(e(detsig_ml))
pnum ex2_3_stats sig_uk_uk S[1,1] sig_uk_ca S[1,2] sig_uk_us S[1,3] sig_ca_ca S[2,2] sig_ca_us S[2,3] sig_us_us S[3,3]
pnum ex2_3_stats detsig e(detsig_ml) mts_aic `lnd'+2*2*9/`T' mts_bic `lnd'+2*9*ln(`T')/`T' mts_hq `lnd'+2*2*9*ln(ln(`T'))/`T'
pnum ex2_3_stats ll e(ll) aic e(aic) sbic e(sbic) hqic e(hqic)

* 2.7 multivariate Ljung-Box statistics of the VAR(2) residuals (MTS mq, adj = 18)
foreach e in uk ca us {
    predict double r_`e', residuals equation(`e')
}
pmq ex2_7_mq 24 18 r_uk r_ca r_us
drop r_*

* 2.10 forecasts (with parameter uncertainty)
fcast compute f_, step(8)
forvalues h = 1/8 {
    foreach e in uk ca us {
        pnum ex2_10_fcast `e'_`h' f_`e'[125+`h']
        pnum ex2_10_fcast_se `e'_`h' f_`e'_se[125+`h']
    }
}
drop f_*

* 2.11-2.12 impulse responses and FEVD of the unrestricted VAR(2)
irf create var2, set(ch02_irf) step(12)
pirf ch02_irf.irf var2 ex2_11 ex2_12_fevd 6

* 2.8 VARchi: joint test that the coefficients with |t| below the threshold
* are zero, on the least-squares fit (dfk)
quietly var uk ca us, lags(1/2) dfk
matrix b = e(b)
local names : colfullnames b
foreach th in 1.645 1.96 {
    local tag = subinstr("`th'", ".", "", .)
    local n = 0
    local acc
    foreach c of local names {
        gettoken eq nm : c, parse(":")
        local nm = substr("`nm'", 2, .)
        if abs(_b[`eq':`nm']/_se[`eq':`nm']) < `th' {
            quietly test [`eq']`nm' = 0, `acc'
            local acc accumulate
            local ++n
        }
    }
    pnum ex2_8_varchi chi2_`tag' r(chi2) df_`tag' `n' p_`tag' r(p)
}

* 2.8 refVAR: the book's refined VAR(2), its nine zeros as constraints
constraint define 1 [uk]L.us = 0
constraint define 2 [uk]L2.uk = 0
constraint define 3 [uk]L2.ca = 0
constraint define 4 [uk]L2.us = 0
constraint define 5 [ca]_cons = 0
constraint define 6 [ca]L2.ca = 0
constraint define 7 [ca]L2.us = 0
constraint define 8 [us]L2.ca = 0
constraint define 9 [us]L2.us = 0
var uk ca us, lags(1/2) constraints(1/9)
pvar ex2_8_refvar uk ca us
matrix S = e(Sigma)
pnum ex2_8_refvar_stats sig_uk_uk S[1,1] sig_uk_ca S[1,2] sig_uk_us S[1,3] sig_ca_ca S[2,2] sig_ca_us S[2,3] sig_us_us S[3,3] ll e(ll)
constraint drop _all

* 2.5 order selection on z/100 (common sample of 112 quarters)
foreach v in uk ca us {
    gen double `v'1 = `v'/100
}
varsoc uk1 ca1 us1, maxlag(13)
pvarsoc ex2_5_varsoc
pmtsorder sec2_5_mts 3 125

parity_close
capture erase ch02_irf.irf
