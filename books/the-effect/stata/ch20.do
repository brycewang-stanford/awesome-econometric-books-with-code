* The Effect (2e), Chapter 20: regression discontinuity -- Stata reference
* run of the chapter's code (graphs left out). Needs rdrobust, rddensity,
* reghdfe and ivreghdfe.
clear all
do effect_setup.do
parity_open ch20

use "$fx/gov_transfers.dta", clear
local step = (.02)/15
egen bins = cut(income_centered), at(-.02(`step').02)
preserve
collapse (mean) support (count) n = support, by(bins)
drop if bins == .
local N = _N
forvalues i = 1/`N' {
    psc ex20_1_bin`i' support[`i']
}
restore

* 20.2.1  OLS with a quadratic, and a triangular kernel weight
use "$fx/gov_transfers.dta", clear
regress support i.participation##c.income_centered##c.income_centered, robust
pex ex20_2_quad
generate w = 1 - 100*abs(income_centered)
replace w = 0 if w < 0
regress support i.participation##c.income_centered [aw = w], robust
pex ex20_3_kernel
rdrobust support income_centered, c(0)
prd ex20_4_rdrobust

* 20.2.2  Fuzzy RD: veteran status and home ownership
use "$fx/mortgages.dta", clear
generate above = qob_minus_kw > 0
keep if abs(qob_minus_kw) < 12
generate interaction_vet = vet_wwko*qob_minus_kw
generate interaction_above = above*qob_minus_kw
ivreghdfe home_ownership nonwhite qob_minus_kw ///
    (vet_wwko interaction_vet = above interaction_above), absorb(bpl qob) robust
pex ex20_5_ivreghdfe
encode bpl, g(bpl_num)
ivregress 2sls home_ownership nonwhite qob_minus_kw i.bpl_num i.qob ///
    (vet_wwko interaction_vet = above interaction_above), robust
pkeep ex20_6_ivregress nonwhite qob_minus_kw vet_wwko interaction_vet

use "$fx/mortgages.dta", clear
keep if abs(qob_minus_kw) <= 12
capture noisily rdrobust home_ownership qob_minus_kw, c(0) fuzzy(vet_wwko) covs(nonwhite bpl qob)
if _rc {
    encode bpl, g(bpl_num)
    rdrobust home_ownership qob_minus_kw, c(0) fuzzy(vet_wwko) covs(nonwhite bpl_num qob)
}
prd ex20_7_fuzzy

* 20.2.4  Density test
use "$fx/gov_transfers_density.dta", clear
keep if abs(income_centered) < .02
rddensity income_centered, c(0)
prdens ex20_8_density
parity_close
