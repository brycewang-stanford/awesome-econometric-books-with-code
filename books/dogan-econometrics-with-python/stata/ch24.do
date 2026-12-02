* Dogan and Taspinar, Chapter 24 -- prediction with many regressors (ch24.do).
* Stock and Watson (4e) Chapter 14: OLS, ridge, lasso and principal components
* regression of school test scores, with 10-fold cross-validation: the small and
* large cases. The very large case is in ch24_vl.do (run it after this file;
* it appends to the same ch24.csv). Programs: ch24_programs.do.
*
* Cross-validation as in sp.shrinkage: ten consecutive blocks of the
* estimation sample (scikit-learn's KFold), the predictors standardised again
* within every training fold, an intercept, and the squared errors of the
* held-out folds pooled. Penalties are those of sp.shrinkage (on the sum of
* squared residuals); Stata standardises with divisor n inside the command, so
*   ridge:  elasticnet ..., alpha(0) lambda(penalty/(n-1))
*   lasso:  lasso ..., lambda(penalty/(2*sqrt(n*(n-1))))
* elasticnet's coordinate descent takes hours on 816 collinear predictors at a
* tolerance that gives the fit to 1e-6, so the ridge is computed in closed form
* in Mata, b = (Z'Z + penalty I)^-1 Z'(y - ybar), Z the predictors standardised
* on the training sample (elasticnet gives the same fit on a small example).
clear
do dg_setup.do
parity_open ch24

use "$dg/ca_school_testscore_insample.dta", clear
append using "$dg/ca_school_testscore_outofsample.dta"
gen byte insample = _n <= 1966
* np.array_split(1966, 10): six folds of 197, then four of 196
gen byte fold = cond(_n <= 6*197, ceil(_n/197), 6 + ceil((_n - 6*197)/196)) if insample
summarize testscore if insample
scalar ybar = r(mean)
gen double testscore_dm = testscore - ybar

do ch24_programs.do

* ============================ the small case ==================================
local small str_s med_income_z te_avgyr_s exp_1000_1999_d
forvalues i = 1/4 {
    zin s_x_`i' = `: word `i' of `small''
}
regress testscore_dm s_x_1 s_x_2 s_x_3 s_x_4 if insample, noconstant
pex sec24_1_ols
predict double p_ols, xb
replace p_ols = ybar + p_ols
rmspe p_ols
scalar s_in = r(in)
scalar s_oos = r(oos)
* the book's cross-validation: no constant, mean of the ten fold RMSEs
scalar cvb = 0
forvalues k = 1/10 {
    quietly regress testscore_dm s_x_1 s_x_2 s_x_3 s_x_4 if insample & fold != `k', noconstant
    quietly predict double pk if fold == `k', xb
    quietly replace pk = (testscore_dm - pk)^2
    quietly summarize pk if fold == `k'
    scalar cvb = cvb + sqrt(r(mean))/10
    drop pk
}
cv_ols s_x_1 s_x_2 s_x_3 s_x_4
pnum sec24_1_rmspe rmspe_in s_in rmspe_oos s_oos rmspe_cv_book cvb rmspe_cv r(cv)

* ============================ the large case ==================================
local large str_s med_income_z te_avgyr_s exp_1000_1999_d frpm_frac_s ///
    ell_frac_s freem_frac_s enrollment_s fep_frac_s edi_s ///
    re_aian_frac_s re_asian_frac_s re_baa_frac_s re_fil_frac_s ///
    re_hl_frac_s re_hpi_frac_s re_tom_frac_s re_nr_frac_s ///
    te_fte_s te_1yr_frac_s te_2yr_frac_s te_tot_fte_rat_s ///
    exp_2000_2999_d exp_3000_3999_d exp_4000_4999_d exp_5000_5999_d ///
    exp_6000_6999_d exp_7000_7999_d exp_8000_8999_d expoc_1000_1999_d ///
    expoc_2000_2999_d expoc_3000_3999_d expoc_4000_4999_d ///
    expoc_5000_5999_d revoc_8010_8099_d revoc_8100_8299_d ///
    revoc_8300_8599_d revoc_8600_8799_d
local K : word count `large'
local XL
forvalues i = 1/`K' {
    zin L_x_`i' = `: word `i' of `large''
    local XL `XL' L_x_`i'
}
forvalues i = 1/`K' {
    forvalues j = `i'/`K' {
        if !(`i' == 1 & `j' == 19) {
            zin L_xx_`i'_`j' = `: word `i' of `large''*`: word `j' of `large''
            local XL `XL' L_xx_`i'_`j'
        }
    }
}
forvalues i = 1/`K' {
    zin L_xxx_`i' = `: word `i' of `large''^3
    local XL `XL' L_xxx_`i'
}
display "`: word count `XL'' predictors"

* OLS
regress testscore `XL' if insample
predict double p_ols_l, xb
rmspe p_ols_l
scalar l_in = r(in)
scalar l_oos = r(oos)
cv_ols `XL'
pnum sec24_2_large_ols rmspe_in l_in rmspe_oos l_oos rmspe_cv r(cv)

* principal components regression
cv_pcr `XL', pmax(60)
matrix M = r(mspe)
ppath sec24_3_large_pcr_cv p M
argmin M
local p = r(j)
scalar cvp = sqrt(M[1, `p'])
fit_pcr `XL', p(`p')
pnum sec24_3_large_pcr p `p' rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvp
fit_pcr `XL', p(51)
pnum sec24_3_large_pcr51 rmspe_in r(in) rmspe_oos r(oos)
quietly pca `XL' if insample, components(20)
matrix Ev = e(Ev)
forvalues j = 1/20 {
    pnum sec24_3_large_scree pc`j' Ev[1,`j']/`: word count `XL''
}

* ridge: the book's grid, 10^3 ... 10^3.75
matrix RG = J(1, 16, .)
forvalues j = 1/16 {
    matrix RG[1, `j'] = 10^(3 + 0.75*(`j' - 1)/15)
}
cv_ridge `XL', grid(RG)
matrix M = r(mspe)
ppath sec24_4_large_ridge_cv a M
argmin M
local j = r(j)
scalar cvr = sqrt(M[1, `j'])
scalar pen = RG[1, `j']
fit_ridge `XL', penalty(`=pen')
pnum sec24_4_large_ridge penalty pen rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvr
fit_ridge `XL', penalty(`=RG[1, 4]')
pnum sec24_4_large_ridge_book rmspe_in r(in) rmspe_oos r(oos)

* lasso: the first 75 of 100 penalties log-spaced from the smallest that sets
* every coefficient to zero down to a thousandth of it
lasso_grid `XL'
cv_pen `XL', grid(LG)
matrix M = r(mspe)
ppath sec24_5_large_lasso_cv l M
argmin M
local j = r(j)
scalar cvl = sqrt(M[1, `j'])
scalar pen = LG[1, `j']
fit_pen `XL', penalty(`=pen')
pnum sec24_5_large_lasso penalty pen nonzero r(nonzero) rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvl
drop L_*

parity_close
