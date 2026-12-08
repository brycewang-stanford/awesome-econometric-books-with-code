* Baltagi, Chapter 9: unbalanced panel data models.
clear all
do bal_setup.do
parity_open ch09

* Tables 9.1-9.3: Harrison and Rubinfeld's hedonic housing equation,
* 506 census tracts in 92 towns
import delimited using "$csv/hedonic.csv", clear asdouble
xtset townid
local x crim zn indus chas nox rm age dis rad tax pt b lst
quietly regress mv `x'
pex ex9_1_ols
quietly xtreg mv `x', fe
pex ex9_1_fe
quietly xtreg mv `x', re
pex ex9_1_re
pnum ex9_1_re_sig sigma_u e(sigma_u) sigma_e e(sigma_e)
* Table 9.3 (xtreg, sa: Swamy-Arora with Baltagi and Chang's unbalanced
* formulas) is not compared: StatsPAI has only Stata's default for
* unbalanced panels (above)
quietly xtreg mv `x', mle
pxall ex9_2
psc ex9_2_ll e(ll)

* Tables 9.5-9.6: nested random effects (states within regions)
import delimited using "$csv/productivity.csv", clear asdouble
xtset state year
quietly mixed gsp private emp hwy water other unemp || region: || state:, mle
pex ex9_5
pnum ex9_5_var region exp(2*_b[lns1_1_1:_cons]) state exp(2*_b[lns2_1_1:_cons]) resid exp(2*_b[lnsig_e:_cons])
psc ex9_5_ll e(ll)
quietly mixed gsp private emp hwy water other unemp || region: || state:, reml
pex ex9_6
pnum ex9_6_var region exp(2*_b[lns1_1_1:_cons]) state exp(2*_b[lns2_1_1:_cons]) resid exp(2*_b[lnsig_e:_cons])
psc ex9_6_ll e(ll)

parity_close
