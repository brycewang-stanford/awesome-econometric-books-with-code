* Cameron and Trivedi, Chapter 25 -- treatment evaluation (mma25p1treatment.do,
* mma25p2matching.do, mma25p3extra.do): NSW with PSID and CPS comparison
* groups. The book's Becker-Ichino attnd/attr/atts/attk (random tie-breaking,
* bootstrap s.e.) are replaced by teffects psmatch (nearest neighbour, all
* ties) and psmatch2 kernel and radius matching on the common support.
clear all
do mma_setup.do
parity_open ch25

capture program drop matching
program define matching
    args prefix y treat
    local Z $Z
    teffects psmatch (`y') (`treat' `Z', logit), atet
    file write pfile "`prefix'_nn,att," %21.0g (_b[ATET:r1vs0.`treat']) "," %21.0g (_se[ATET:r1vs0.`treat']) _n
    psmatch2 `treat' `Z', outcome(`y') kernel kerneltype(normal) bwidth(0.06) common logit
    pnum `prefix'_kernel att r(att)
    psmatch2 `treat' `Z', outcome(`y') radius caliper(0.001) common logit
    pnum `prefix'_radius_r3 att r(att)
    psmatch2 `treat' `Z', outcome(`y') radius caliper(0.0001) common logit
    pnum `prefix'_radius_r4 att r(att)
end

infile TREAT AGE EDUC BLACK HISP MARR RE74 RE75 RE78 U74 U75 using "$mma/nswpsid.da1", clear
replace U74 = RE74 == 0
replace U75 = RE75 == 0
gen AGESQ = AGE*AGE
gen EDUCSQ = EDUC*EDUC
gen NODEGREE = EDUC < 12
gen RE74SQ = RE74*RE74
gen RE75SQ = RE75*RE75
gen U74BLACK = U74*BLACK
gen U74HISP = U74*HISP
save "$mma/nswpsid_ch25.dta", replace

* ---- Table 25.4 ----
global XLIST AGE AGESQ EDUC NODEGREE BLACK HISP RE74 RE75
regress RE78 TREAT
pex sec25_8_treatcontrol
regress RE78 TREAT, robust
pex sec25_8_treatcontrol_robust
regress RE78 TREAT $XLIST
pex sec25_8_controlfunction
regress RE78 TREAT $XLIST, robust
pex sec25_8_controlfunction_robust
local tx
foreach v of global XLIST {
    gen T`v' = TREAT*`v'
    local tx `tx' T`v'
}
regress RE78 TREAT $XLIST `tx'
pex sec25_8_interacted
gen id = _n
gen EARNS1 = RE75
gen EARNS2 = RE78
reshape long EARNS, i(id) j(year)
gen dyear2 = year == 2
gen Tdyear2 = TREAT*dyear2
regress EARNS Tdyear2 TREAT dyear2
pex sec25_8_did
regress EARNS Tdyear2 TREAT dyear2, robust
pex sec25_8_did_robust
regress EARNS Tdyear2 TREAT dyear2 AGE AGESQ EDUC NODEGREE BLACK HISP
pex sec25_8_did_controls
regress EARNS Tdyear2 if TREAT == 1
pex sec25_8_beforeafter
regress EARNS Tdyear2 if TREAT == 1, robust
pex sec25_8_beforeafter_robust

* ---- propensity score, trimming and strata ----
use "$mma/nswpsid_ch25.dta", clear
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
logit TREAT AGE AGESQ EDUC EDUCSQ MARR NODEGREE BLACK HISP RE74 RE75 RE74SQ RE75SQ U74BLACK, tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec25_8_pscore_logit
predict PSCORE
quietly summarize PSCORE if TREAT == 1
scalar tmin = r(min)
scalar tmax = r(max)
quietly summarize PSCORE if TREAT == 0
scalar lo = max(tmin, r(min))
scalar hi = min(tmax, r(max))
drop if PSCORE < lo | PSCORE > hi
quietly summarize TREAT
local ntr = r(sum)
quietly summarize PSCORE
pnum sec25_8_trimmed n r(N) n_treated `ntr' mean_pscore r(mean)
gen PSCORESQ = PSCORE*PSCORE
regress RE78 TREAT PSCORE PSCORESQ
pex sec25_8_pscore_reg
gen STRATA = min(max(ceil(PSCORE*10), 1), 10)
local sum = 0
local sumwgt = 0
local count = 0
forvalues i = 1/10 {
    local addon = 0
    local tobs = 0
    capture {
        quietly regress RE78 TREAT $XLIST if STRATA == `i'
        local addon = _b[TREAT]
        quietly count if TREAT == 1 & STRATA == `i'
        local tobs = r(N)
    }
    if `addon' != 0 & !missing(`addon') {
        local sum = `sum' + `addon'*`tobs'
        local sumwgt = `sumwgt' + `tobs'
        local count = `count' + 1
    }
}
pnum sec25_8_strata_att att `sum'/`sumwgt' n_strata `count'

* ---- Table 25.6: matching ----
use "$mma/nswpsid_ch25.dta", clear
global Z AGE AGESQ EDUC EDUCSQ MARR NODEGREE BLACK HISP RE74 RE75 RE74SQ U74 U75 U74HISP
matching sec25_8_dw02 RE78 TREAT
global Z AGE AGESQ EDUC EDUCSQ MARR NODEGREE BLACK HISP RE74 RE75 RE74SQ U74 U75 U74HISP RE75SQ
matching sec25_8_dw02_re75sq RE78 TREAT
global Z AGE AGESQ EDUC EDUCSQ MARR NODEGREE BLACK HISP RE74 RE75 RE74SQ RE75SQ U74BLACK
matching sec25_8_dw99 RE78 TREAT

use "$mma/nswre74_treated.dta", clear
append using "$mma/nswre74_control.dta"
regress re78 treat
pex sec25_8_nsw_experiment

use "$mma/propensity_cps.dta", clear
replace u74 = re74 == 0
replace u75 = re75 == 0
gen age2 = age*age
gen age3 = age2*age
gen edu2 = edu*edu
gen edure74 = edu*re74
gen re742 = re74*re74
gen re752 = re75*re75
gen blacku74 = black*u74
global Z age age2 age3 edu edu2 married nodegree black hisp re74 re75 u74 u75 edure74
matching sec25_8_cpsdw02 re78 treat
global Z age age2 edu edu2 nodegree married black hisp re74 re75 u74 u75 edure74 age3
matching sec25_8_cpsdw99 re78 treat
global Z age age2 edu edu2 married black hisp re74 re75 re742 re752 blacku74
matching sec25_8_cpsbi02 re78 treat

parity_close
