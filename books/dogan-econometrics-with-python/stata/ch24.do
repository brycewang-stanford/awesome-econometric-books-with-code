* Dogan and Taspinar, Chapter 24 -- prediction with many regressors (ch24.do).
* Stock and Watson (4e) Chapter 14: OLS, ridge, lasso and principal components
* regression of school test scores, with 10-fold cross-validation.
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

capture program drop zin
program define zin
    * zin newvar = expression: standardised with in-sample mean and sd
    gettoken v 0 : 0
    gettoken eq 0 : 0, parse("=")
    quietly gen double `v' = `0'
    quietly summarize `v' if insample
    quietly replace `v' = (`v' - r(mean))/r(sd)
end

capture program drop rmspe
program define rmspe, rclass
    * rmspe <prediction>: in-sample and out-of-sample root MSPE
    tempvar e2
    quietly gen double `e2' = (testscore - `1')^2
    quietly summarize `e2' if insample
    return scalar in = sqrt(r(mean))
    quietly summarize `e2' if !insample
    return scalar oos = sqrt(r(mean))
end

* ---- cross-validation: SSE of the held-out folds, one column per candidate ----
capture program drop cv_ols
program define cv_ols, rclass
    syntax varlist
    tempvar p
    scalar sse = 0
    forvalues k = 1/10 {
        quietly regress testscore `varlist' if insample & fold != `k'
        quietly predict double `p' if fold == `k', xb
        quietly replace `p' = (testscore - `p')^2
        quietly summarize `p' if fold == `k'
        scalar sse = sse + r(sum)
        drop `p'
    }
    return scalar cv = sqrt(sse/1966)
end

capture program drop cv_pcr
program define cv_pcr, rclass
    syntax varlist, pmax(integer)
    matrix S = J(1, `pmax', 0)
    tempvar tr te
    forvalues k = 1/10 {
        quietly gen byte `tr' = insample & fold != `k'
        quietly gen byte `te' = fold == `k'
        mata: st_matrix("S", st_matrix("S") + pcr_sse("`varlist'", "`tr'", "`te'", `pmax'))
        drop `tr' `te'
    }
    matrix S = S/1966
    return matrix mspe = S
end

capture program drop cv_pen
program define cv_pen, rclass
    * cv_pen varlist, grid(matrix of lasso penalties)
    syntax varlist, grid(name)
    local G = colsof(`grid')
    matrix S = J(1, `G', 0)
    forvalues k = 1/10 {
        quietly count if insample & fold != `k'
        local n = r(N)
        * the grid decreases, as Stata's lambda list must; ID j is grid point j
        local lams
        forvalues j = 1/`G' {
            local lams `lams' `=`grid'[1, `j']/(2*sqrt(`n'*(`n' - 1)))'
        }
        quietly lasso linear testscore `varlist' if insample & fold != `k', ///
            selection(none) lambda(`lams') stop(0)
        forvalues j = 1/`G' {
            quietly lassoselect id = `j'
            quietly predict double ph if fold == `k', penalized
            quietly replace ph = (testscore - ph)^2
            quietly summarize ph if fold == `k'
            matrix S[1, `j'] = S[1, `j'] + r(sum)
            drop ph
        }
    }
    matrix S = S/1966
    return matrix mspe = S
end


capture mata: mata drop ridge_sse()
capture mata: mata drop pcr_sse()
mata:
// SSE of the held-out rows (testvar) of ridge fits on the training rows
// (trainvar), one per penalty in P
real rowvector ridge_sse(string scalar xv, string scalar trainvar,
                         string scalar testvar, real rowvector P)
{
    real matrix X, Xt, Z, V
    real rowvector c, s, d, out
    real colvector y, yt, zy, b, e
    real scalar ybar, j
    st_view(X = ., ., xv, trainvar)
    st_view(y = ., ., "testscore", trainvar)
    st_view(Xt = ., ., xv, testvar)
    st_view(yt = ., ., "testscore", testvar)
    c = mean(X)
    s = sqrt(colsum((X :- c):^2) :/ (rows(X) - 1))
    Z = (X :- c) :/ s
    ybar = mean(y)
    symeigensystem(cross(Z, Z), V = ., d = .)
    zy = V' * cross(Z, y :- ybar)
    Z = (Xt :- c) :/ s
    out = J(1, cols(P), .)
    for (j = 1; j <= cols(P); j++) {
        b = V * (zy :/ (d' :+ P[j]))
        e = yt :- ybar :- Z * b
        out[j] = cross(e, e)
    }
    return(out)
}

// SSE of the held-out rows of principal components regressions with
// 1, ..., pmax components of the training rows (the same computation as
// pca, predict ..., score and regress, here once per fold)
real rowvector pcr_sse(string scalar xv, string scalar trainvar,
                       string scalar testvar, real scalar pmax)
{
    real matrix X, Xt, Z, V, T, Tt
    real rowvector c, s, d, g, out
    real colvector y, yt, e
    real scalar ybar, p
    st_view(X = ., ., xv, trainvar)
    st_view(y = ., ., "testscore", trainvar)
    st_view(Xt = ., ., xv, testvar)
    st_view(yt = ., ., "testscore", testvar)
    c = mean(X)
    s = sqrt(colsum((X :- c):^2) :/ (rows(X) - 1))
    Z = (X :- c) :/ s
    ybar = mean(y)
    symeigensystem(cross(Z, Z), V = ., d = .)
    T = Z * V[., 1..pmax]
    g = (cross(T, y :- ybar) :/ colsum(T:^2)')'
    Tt = ((Xt :- c) :/ s) * V[., 1..pmax]
    e = yt :- ybar
    out = J(1, pmax, .)
    for (p = 1; p <= pmax; p++) {
        e = e - Tt[., p] * g[p]
        out[p] = cross(e, e)
    }
    return(out)
}
end

capture program drop cv_ridge
program define cv_ridge, rclass
    syntax varlist, grid(name)
    matrix S = J(1, colsof(`grid'), 0)
    tempvar tr te
    forvalues k = 1/10 {
        quietly gen byte `tr' = insample & fold != `k'
        quietly gen byte `te' = fold == `k'
        mata: st_matrix("S", st_matrix("S") + ridge_sse("`varlist'", "`tr'", "`te'", st_matrix("`grid'")))
        drop `tr' `te'
    }
    matrix S = S/1966
    return matrix mspe = S
end

capture program drop fit_ridge
program define fit_ridge, rclass
    syntax varlist, penalty(real)
    tempvar oos
    quietly gen byte `oos' = !insample
    mata: st_numscalar("r_in", sqrt(ridge_sse("`varlist'", "insample", "insample", `penalty')/1966))
    mata: st_numscalar("r_oos", sqrt(ridge_sse("`varlist'", "insample", "`oos'", `penalty')/1966))
    return scalar in = r_in
    return scalar oos = r_oos
end

capture program drop fit_pen
program define fit_pen, rclass
    * fit_pen varlist, penalty(#): the lasso on the estimation sample
    syntax varlist, penalty(real)
    quietly lasso linear testscore `varlist' if insample, selection(none) ///
        lambda(`=`penalty'/(2*sqrt(1966*1965))') stop(0) tolerance(1e-10)
    quietly lassoselect id = 1
    local nz = colsof(e(b)) - 1
    quietly predict double ph, penalized
    rmspe ph
    return scalar nonzero = `nz'
    return scalar in = r(in)
    return scalar oos = r(oos)
    drop ph
end

capture program drop fit_pcr
program define fit_pcr, rclass
    syntax varlist, p(integer)
    quietly pca `varlist' if insample, components(`p')
    quietly predict double pc1-pc`p', score
    quietly regress testscore pc1-pc`p' if insample
    quietly predict double ph, xb
    rmspe ph
    return scalar in = r(in)
    return scalar oos = r(oos)
    drop ph pc1-pc`p'
end

capture program drop argmin
program define argmin, rclass
    * argmin <row matrix>: position of the smallest element
    local best = 1
    forvalues j = 2/`=colsof(`1')' {
        if `1'[1, `j'] < `1'[1, `best'] local best = `j'
    }
    return scalar j = `best'
end

capture program drop ppath
program define ppath
    * ppath <id> <prefix> <matrix of MSPE>: export the root MSPE path
    forvalues j = 1/`=colsof(`3')' {
        pnum `1' `2'`j' sqrt(`3'[1,`j'])
    }
end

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
capture program drop lasso_grid
program define lasso_grid
    * lasso_grid varlist: matrix LG, the first 75 points of sp.shrinkage's default lasso grid
    syntax varlist
    mata: st_view(Z = ., ., "`varlist'", "insample")
    mata: st_view(y = ., ., "testscore", "insample")
    mata: st_numscalar("top", 2*max(abs((Z :- mean(Z))' * (y :- mean(y)))))
    matrix LG = J(1, 75, .)
    forvalues j = 1/75 {
        matrix LG[1, `j'] = 10^(log10(top) - 3*(`j' - 1)/99)
    }
end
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

* ========================== the very large case ===============================
local vl str_s te_avgyr_s exp_1000_1999_d med_income_z frpm_frac_s ///
    ell_frac_s freem_frac_s enrollment_s fep_frac_s edi_s ///
    re_aian_frac_s re_asian_frac_s re_baa_frac_s re_fil_frac_s ///
    re_hl_frac_s re_hpi_frac_s re_tom_frac_s re_nr_frac_s ///
    te_fte_s te_1yr_frac_s te_2yr_frac_s te_tot_fte_rat_s ///
    exp_2000_2999_d exp_3000_3999_d exp_4000_4999_d exp_5000_5999_d ///
    exp_6000_6999_d exp_7000_7999_d exp_8000_8999_d expoc_1000_1999_d ///
    expoc_2000_2999_d expoc_3000_3999_d expoc_4000_4999_d ///
    expoc_5000_5999_d revoc_8010_8099_d revoc_8100_8299_d ///
    revoc_8300_8599_d revoc_8600_8799_d age_frac_5_17_z ///
    age_frac_18_24_z age_frac_25_34_z age_frac_35_44_z ///
    age_frac_45_54_z age_frac_55_64_z age_frac_65_74_z ///
    age_frac_75_older_z pop_1_older_z sex_frac_male_z ///
    ms_frac_now_married_z ms_frac_now_divorced_z ///
    ms_frac_now_widowed_z ed_frac_hs_z ed_frac_sc_z ///
    ed_frac_ba_z ed_frac_grd_z hs_frac_own_z ///
    moved_frac_samecounty_z moved_frac_difcounty_z ///
    moved_frac_difstate_z moved_frac_abroad_z
local binary charter_s yrcal_s unified_d la_unified_d sd_unified_d
local school str_s te_avgyr_s exp_1000_1999_d frpm_frac_s ell_frac_s ///
    freem_frac_s enrollment_s fep_frac_s edi_s ///
    re_aian_frac_s re_asian_frac_s re_baa_frac_s re_fil_frac_s ///
    re_hl_frac_s re_hpi_frac_s re_tom_frac_s re_nr_frac_s ///
    te_fte_s te_1yr_frac_s te_2yr_frac_s te_tot_fte_rat_s
local K : word count `vl'
local XV
forvalues i = 1/`K' {
    zin V_x_`i' = `: word `i' of `vl''
    local XV `XV' V_x_`i'
}
forvalues i = 1/`K' {
    forvalues j = `i'/`K' {
        if !(`i' == 1 & `j' == 19) {
            zin V_xx_`i'_`j' = `: word `i' of `vl''*`: word `j' of `vl''
            local XV `XV' V_xx_`i'_`j'
        }
    }
}
forvalues i = 1/`K' {
    zin V_xxx_`i' = `: word `i' of `vl''^3
    local XV `XV' V_xxx_`i'
}
forvalues i = 1/5 {
    zin V_bx_`i' = `: word `i' of `binary''
    local XV `XV' V_bx_`i'
}
forvalues i = 1/5 {
    forvalues j = 1/21 {
        zin V_bxy_`i'_`j' = `: word `i' of `binary''*`: word `j' of `school''
        local XV `XV' V_bxy_`i'_`j'
    }
}
display "`: word count `XV'' predictors"

cv_pcr `XV', pmax(70)
matrix M = r(mspe)
ppath sec24_6_vlarge_pcr_cv p M
argmin M
local p = r(j)
scalar cvp = sqrt(M[1, `p'])
fit_pcr `XV', p(`p')
pnum sec24_6_vlarge_pcr p `p' rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvp
fit_pcr `XV', p(54)
pnum sec24_6_vlarge_pcr54 rmspe_in r(in) rmspe_oos r(oos)
quietly pca `XV' if insample, components(20)
matrix Ev = e(Ev)
forvalues j = 1/20 {
    pnum sec24_6_vlarge_scree pc`j' Ev[1,`j']/`: word count `XV''
}

cv_ridge `XV', grid(RG)
matrix M = r(mspe)
ppath sec24_7_vlarge_ridge_cv a M
argmin M
local j = r(j)
scalar cvr = sqrt(M[1, `j'])
scalar pen = RG[1, `j']
fit_ridge `XV', penalty(`=pen')
pnum sec24_7_vlarge_ridge penalty pen rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvr

lasso_grid `XV'
cv_pen `XV', grid(LG)
matrix M = r(mspe)
ppath sec24_8_vlarge_lasso_cv l M
argmin M
local j = r(j)
scalar cvl = sqrt(M[1, `j'])
scalar pen = LG[1, `j']
fit_pen `XV', penalty(`=pen')
pnum sec24_8_vlarge_lasso penalty pen nonzero r(nonzero) rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvl

parity_close
