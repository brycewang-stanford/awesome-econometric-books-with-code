* Baum, IMEUS 2e, Chapter 9 -- panel-data models (author's ch9.do).
* Numbered ex9_1, ex9_2, ... in the order of the do-file.
* Stata 19 commands replaced by their Stata 18 equivalents:
*   xtreg ..., cre      -> the Mundlak regression: xtreg ..., re with the panel
*                          means of the time-varying regressors added;
*   xtreg ..., fe absorb(year ind_code) -> xtreg ..., fe with i.year i.ind_code.
* Uses xtabond2 (Roodman; SSC).
clear all
do bm_setup.do
parity_open ch09

use "$im/traffic", clear
xtset state year
xtsum fatal beertax spircons unrate perincK state year
foreach v in fatal beertax spircons unrate perincK {
    quietly xtsum `v'
    pnum ex9_1 mean_`v' r(mean) sd_`v' r(sd) sdb_`v' r(sd_b) sdw_`v' r(sd_w) min_`v' r(min) max_`v' r(max) minb_`v' r(min_b) maxb_`v' r(max_b) minw_`v' r(min_w) maxw_`v' r(max_w)
}

xtreg fatal beertax spircons unrate perincK, fe
pex ex9_2
pnum ex9_2_stats sigma_u e(sigma_u) sigma_e e(sigma_e) rho_fe e(rho) r2_w e(r2_w) F_f e(F_f)

xtreg fatal beertax spircons unrate perincK i.year, fe
pex ex9_3
testparm i.year
ptest ex9_3_test F

xtreg fatal beertax spircons unrate perincK, be
pex ex9_4

xtreg fatal beertax spircons unrate perincK, re
pex ex9_5
pnum ex9_5_stats sigma_u e(sigma_u) sigma_e e(sigma_e) theta e(theta)

xtreg fatal beertax spircons unrate perincK, fe
estimates store fix
quietly xtreg fatal beertax spircons unrate perincK, re
estimates store ran
hausman fix ran
pnum ex9_6 chi2 r(chi2) df r(df) p r(p)

* xtreg fatal beertax spircons unrate perincK i.year i.reg, cre   (Stata 19)
foreach v in beertax spircons unrate perincK {
    bysort state: egen double m_`v' = mean(`v')
}
xtreg fatal beertax spircons unrate perincK i.year i.reg m_beertax m_spircons m_unrate m_perincK, re
pex ex9_7
test 2.reg 3.reg 4.reg
ptest ex9_7_test chi2

use "$wu/nlswork", clear
xtset
* xtreg ln_wage south ttl_exp tenure i.occ_code, fe absorb(year ind_code)   (Stata 19)
xtreg ln_wage south ttl_exp tenure i.occ_code i.year i.ind_code, fe
pex ex9_8
testparm i.occ_code
ptest ex9_8_test F

use "$im/traffic", clear
tsset
xtabond2 fatal L.fatal spircons i.year, ///
gmmstyle(L.fatal) ///
ivstyle(spircons i.year) twostep robust noleveleq
pex ex9_9
pnum ex9_9_stats j e(hansen) jdf e(hansen_df) ar1 e(ar1) ar2 e(ar2) ninst e(j)

xtabond2 fatal L.fatal spircons i.year, ///
gmmstyle(L.fatal) ///
ivstyle( spircons i.year, equation(level)) twostep robust
pex ex9_10
pnum ex9_10_stats j e(hansen) jdf e(hansen_df) ar1 e(ar1) ar2 e(ar2) ninst e(j)
* The same model with the year effects normalised as in sp.xtabond(time_dummies=True):
* 1988 is left out instead of the 1984 dummy that i.year drops here
forvalues y = 1983/1987 {
    generate double y`y' = year == `y'
}
xtabond2 fatal L.fatal spircons y1983-y1987, ///
gmmstyle(L.fatal) ///
ivstyle(spircons y1983-y1987, equation(level)) twostep robust
pex ex9_10_td

use "$im/4klem_wide_defl", clear
tsset
summarize *d year, separator(5)
psumm ex9_11 pi32d pk32d pl32d pe32d pm32d pi35d pe35d

local eqn ""
forvalues i = 32/35 {
        local eqn "`eqn' (pi`i'd L.pi`i'd pk`i'd pl`i'd pe`i'd pm`i'd) "
}
sureg `eqn', corr
forvalues i = 32/35 {
    pex ex9_12_pi`i'd, eq(pi`i'd)
}
matrix S = e(Sigma)
pnum ex9_12_sigma s11 S[1,1] s21 S[2,1] s44 S[4,4] chi2bp e(chi2_bp)

test ([pi32d]pe32d = [pi33d]pe33d) ([pi32d]pe32d = [pi34d]pe34d) ///
     ([pi32d]pe32d = [pi35d]pe35d)
ptest ex9_13 chi2

constraint define 1 [pi32d]pe32d = [pi33d]pe33d
constraint define 2 [pi32d]pe32d = [pi34d]pe34d
constraint define 3 [pi32d]pe32d = [pi35d]pe35d
sureg `eqn', notable c(1 2 3)
forvalues i = 32/35 {
    pex ex9_14_pi`i'd, eq(pi`i'd)
}

use "$wu/grunfeld", clear
keep if company<5
tsset company year
rolling _b, window(8) saving("`c(tmpdir)'/roll_invest", replace) nodots: ///
   regress mvalue invest kstock time
use "`c(tmpdir)'/roll_invest", clear
sort company start
foreach v in invest kstock time cons {
    mkmat _b_`v', matrix(R)
    pmat ex9_15_`v' R
}
pnum ex9_15_n n _N

parity_close
