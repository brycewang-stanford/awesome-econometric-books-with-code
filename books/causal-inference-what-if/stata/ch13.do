* What If, Chapter 13 (programs 13.1-13.4): standardization and the
* parametric g-formula -- Stata reference run of chapter13.do. The bootstrap
* reads the resamples drawn by whatif_data.py.
clear all
do wif_setup.do
parity_open ch13

global X sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity ///
    c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71

* Program 13.1
use "$wif/nhefs.dta", clear
glm wt82_71 qsmk $X qsmk##c.smokeintensity
pex ex13_1_glm
predict meanY
psum ex13_1_meanY meanY
qui summarize meanY if seqn == 24770
psc ex13_1_id24770 r(mean)
qui summarize wt82_71
psc ex13_1_observed r(mean)

* Program 13.2  Standardization of Table 2.2
clear
input str10 ID L A Y
"Rheia" 0 0 0
"Kronos" 0 0 1
"Demeter" 0 0 0
"Hades" 0 0 0
"Hestia" 0 1 0
"Poseidon" 0 1 0
"Hera" 0 1 0
"Zeus" 0 1 1
"Artemis" 1 0 1
"Apollo" 1 0 1
"Leto" 1 0 0
"Ares" 1 1 1
"Athena" 1 1 1
"Hephaestus" 1 1 1
"Aphrodite" 1 1 1
"Cyclope" 1 1 1
"Persephone" 1 1 1
"Hermes" 1 1 0
"Hebe" 1 1 0
"Dionysus" 1 1 0
end
expand 2, generate(interv)
expand 2 if interv == 0, generate(interv2)
replace interv = -1 if interv2 == 1
drop interv2
replace Y = . if interv != -1
replace A = 0 if interv == 0
replace A = 1 if interv == 1
regress Y A##L
pex ex13_2_reg
predict predY, xb
qui summarize predY if interv == -1
psc ex13_2_observed r(mean)
qui summarize predY if interv == 0
local m0 = r(mean)
psc ex13_2_a0 r(mean)
qui summarize predY if interv == 1
psc ex13_2_a1 r(mean)
psc ex13_2_diff r(mean) - `m0'

* Program 13.3  Standardization in NHEFS
use "$wif/nhefs.dta", clear
expand 2, generate(interv)
expand 2 if interv == 0, generate(interv2)
replace interv = -1 if interv2 == 1
drop interv2
replace wt82_71 = . if interv != -1
replace qsmk = 0 if interv == 0
replace qsmk = 1 if interv == 1
regress wt82_71 qsmk $X qsmk#c.smokeintensity
pex ex13_3_reg
predict predY, xb
qui summarize predY if interv == -1
psc ex13_3_observed r(mean)
qui summarize predY if interv == 0
local m0 = r(mean)
psc ex13_3_a0 r(mean)
qui summarize predY if interv == 1
local m1 = r(mean)
psc ex13_3_a1 r(mean)
psc ex13_3_diff `m1' - `m0'

* Program 13.4  Bootstrap on the shared resamples
import delimited using "$wif/boot_ch13.csv", clear
tempfile draws
save `draws'
tempname pf
tempfile res
postfile `pf' a0 a1 diff using `res'
forvalues r = 1/10 {
    use `draws', clear
    keep if rep == `r'
    merge m:1 seqn using "$wif/nhefs.dta", keep(match) nogenerate
    expand 2, generate(interv_b)
    expand 2 if interv_b == 0, generate(interv2_b)
    replace interv_b = -1 if interv2_b == 1
    drop interv2_b
    replace wt82_71 = . if interv_b != -1
    replace qsmk = 0 if interv_b == 0
    replace qsmk = 1 if interv_b == 1
    qui regress wt82_71 qsmk $X qsmk#c.smokeintensity
    predict predY_b, xb
    qui summarize predY_b if interv_b == 0
    local b0 = r(mean)
    qui summarize predY_b if interv_b == 1
    post `pf' (`b0') (r(mean)) (r(mean) - `b0')
}
postclose `pf'
use `res', clear
forvalues r = 1/10 {
    psc ex13_4_rep`r' diff[`r']
}
local k = 0
foreach v in a0 a1 diff {
    qui summarize `v'
    psc ex13_4_mean_`v' r(mean)
    psc ex13_4_se_`v' r(sd)
}
parity_close
