* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 6 -- principal components, VARX, multivariate regression, factor
* analysis and diffusion-index forecasts (rcommands_ch6.txt).
clear all
do mts_setup.do
parity_open ch06

* 6.2 durable goods: PCA of the levels and of VAR(1), VAR(2) residuals
import delimited using "$csv/m-amdur.csv", clear asdouble
foreach v in newor totinv unfill vship {
    replace `v' = `v'/1000
}
gen t = _n
tsset t
pca newor totinv unfill vship, covariance
ppca ex6_2_pca
forvalues p = 1/2 {
    var newor totinv unfill vship, lags(1/`p')
    pvar ex6_2_var`p' newor totinv unfill vship
    foreach v in newor totinv unfill vship {
        predict double r_`v', residuals equation(`v')
    }
    pca r_newor r_totinv r_unfill r_vship, covariance
    ppca ex6_2_pca_res`p'
    drop r_*
}

* 6.3 gasoline and heating oil: VARorder, VARX(2, 1)
import delimited using "$csv/m-gasoil.csv", clear asdouble
rename (greg) (Greg)
gen t = _n
tsset t
varsoc Greg hoil, maxlag(13)
pvarsoc ex6_3_varsoc
pmtsorder ex6_3_mts 2 226
var Greg hoil, lags(1/2) exog(oilp gasp L.oilp L.gasp)
pvar ex6_3_varx Greg hoil
* refVARX(m1, thres=1): the book's five zeros
constraint define 1 [hoil]_cons = 0
constraint define 2 [hoil]L.Greg = 0
constraint define 3 [Greg]L2.hoil = 0
constraint define 4 [hoil]L2.Greg = 0
constraint define 5 [hoil]L2.hoil = 0
var Greg hoil, lags(1/2) exog(oilp gasp L.oilp L.gasp) constraints(1/5)
pvar ex6_3_refvarx Greg hoil
constraint drop _all

* 6.4 multivariate linear regression and VARorder of its residuals
foreach v in Greg hoil {
    regress `v' oilp gasp
    pex ex6_4_mlm_`v'
    predict double e_`v', residuals
}
varsoc e_Greg e_hoil, maxlag(13)
pvarsoc ex6_4_res_varsoc
pmtsorder ex6_4_res_mts 2 226

* 6.5 log GDP levels: VARorder and VAR(3)
import delimited using "$csv/q-gdp-ukcaus.csv", clear asdouble
foreach v in uk ca us {
    replace `v' = ln(`v')
}
gen t = _n
tsset t
varsoc uk ca us, maxlag(13)
pvarsoc ex6_5_varsoc
pmtsorder ex6_5_mts 3 126
var uk ca us, lags(1/3)
pvar ex6_5_var3 uk ca us

* 6.6 ten stocks: PCA of the scaled log returns, ML factor analysis
import delimited using "$csv/m-tenstocks.csv", clear asdouble case(preserve)
foreach v of varlist TXN-GS {
    replace `v' = ln(`v'+1)
    gen double sq = `v'^2
    quietly summarize sq
    replace `v' = `v'/sqrt(r(sum)/(r(N)-1))
    drop sq
}
pca TXN-GS, covariance
ppca ex6_6_pca
* tight tolerances: the default stops about 1e-4 short of the maximum, and
* tolerance(1e-10) still leaves the small loadings 1e-4 (relative) short
factor TXN-GS, ml factors(3) tolerance(1e-14) ltolerance(1e-16) iterate(5000)
pfactor ex6_6_factanal
psignvec ex6_6_loadings e(L)

* 6.7 SWfore: diffusion-index forecasts, 350 rows in sample
import delimited using "$csv/m-unempstatesAdj.csv", clear asdouble case(preserve)
gen t = _n
tsset t
unab S : AL-WY
local first : word 1 of `S'
gen double y = D.`first'
local j 0
forvalues l = 1/4 {
    foreach v of local S {
        local ++j
        gen double x`j' = L`l'D.`v'
    }
}
keep if t >= 6
keep y x*
gen n = _n
foreach m in 10 20 30 50 200 {
    pca x1-x200 if n <= 350, components(`m')
    predict double f1-f`m', score
    regress y f1-f`m' if n <= 350
    predict double yh
    gen double e2 = (y - yh)^2 if n > 350
    quietly summarize e2
    local mse_`m' = r(mean)
    drop f1-f`m' yh e2
}
file write pfile "ex6_7_swfore,mse_10," %21.0g (`mse_10') ",0" _n
file write pfile "ex6_7_swfore,mse_20," %21.0g (`mse_20') ",0" _n
file write pfile "ex6_7_swfore,mse_30," %21.0g (`mse_30') ",0" _n
file write pfile "ex6_7_swfore,mse_50," %21.0g (`mse_50') ",0" _n
file write pfile "ex6_7_swfore,mse_200," %21.0g (`mse_200') ",0" _n

parity_close
