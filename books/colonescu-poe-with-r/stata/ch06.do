* Colonescu, Principles of Econometrics with R, Chapter 6 (ch06.do).
clear all
do rp_setup.do
parity_open ch06

use "$rp/andy.dta", clear
gen advert2 = advert^2
regress sales price
local SSEr = e(rss)
regress sales price advert advert2
local SSEu = e(rss)
local fval = ((`SSEr'-`SSEu')/2)/(`SSEu'/(75-4))
local rsq = e(r2)
local adj = e(r2_a)
local sig = e(rmse)
local F = e(F)
local ll = e(ll)
estat ic
matrix S = r(S)
local aic = S[1,5]
local bic = S[1,6]
test advert advert2
pnum sec6_1 SSEu `SSEu' SSEr `SSEr' fval `fval' pval Ftail(2,71,`fval') fcr invFtail(2,71,0.05) F_lh r(F) p_lh r(p)
pnum sec6_1_glance rsq `rsq' adjrsq `adj' sighat `sig' F `F' logL `ll' AIC `aic' BIC `bic'
test (advert + 3.8*advert2 = 1) (_cons + 6*price + 1.9*advert + 3.61*advert2 = 80)
psc sec6_2 r(F)

* 6.7 prediction interval
local tcr = invttail(e(df_r), 0.025)
set obs 76
replace price = 6 in 76
replace advert = 1.9 in 76
replace advert2 = 1.9^2 in 76
predict yhat in 76
predict sef in 76, stdf
pnum sec6_7 fit yhat[76] lwr yhat[76]-`tcr'*sef[76] upr yhat[76]+`tcr'*sef[76]

use "$rp/edu_inc.dta", clear
regress faminc he we
pex sec6_3_correct
regress faminc he
pex sec6_3_omitted
regress faminc he we kl6
pex sec6_4_correct
regress faminc he we kl6 xtra_x5 xtra_x6
pex sec6_4_irrelevant
local args
local j = 0
foreach v in "he" "he we" "he we kl6" "he we kl6 xtra_x5 xtra_x6" {
    local ++j
    quietly regress faminc `v'
    local r2 = e(r2)
    local a2 = e(r2_a)
    quietly estat ic
    matrix S = r(S)
    local args `args' rsq`j' `r2' adjrsq`j' `a2' aic`j' `=S[1,5]' bic`j' `=S[1,6]'
}
pnum sec6_5 `args'
* RESET with the fitted values squared (and cubed), as lmtest::resettest
regress faminc he we kl6
predict yh
* rescaled: Stata's test drops the constraint on a coefficient of order 1e-5 (F is scale-free)
gen yh2 = (yh/1e4)^2
gen yh3 = (yh/1e4)^3
quietly regress faminc he we kl6 yh2
test yh2
psc sec6_5_reset2 r(F)
quietly regress faminc he we kl6 yh2 yh3
test yh2 yh3
psc sec6_5_reset23 r(F)

use "$rp/cars.dta", clear
regress mpg cyl
pex sec6_6_simple
regress mpg cyl eng wgt
pex sec6_6
estat vif
* estat vif sorts by VIF: write them in the order cyl eng wgt
local args
forvalues j = 1/3 {
    local nm = r(name_`j')
    local v_`nm' = r(vif_`j')
}
pnum sec6_6_vif cyl `v_cyl' eng `v_eng' wgt `v_wgt'

parity_close
