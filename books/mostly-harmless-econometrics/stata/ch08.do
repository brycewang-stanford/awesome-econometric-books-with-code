* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 8 --
* Stata reference run. Table 8.1.1: the design of the authors' mc_robust.do
* on normal draws made once by mhe_data.py (2,000 replications per panel),
* so that Stata and StatsPAI estimate the same samples. Table 8.2.1: the
* authors' krueger.do (Pischke's moulton.ado and Frandsen's brl.ado from the
* MHE Data Archive). Run `python mhe_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
adopath + "$mhe"
parity_open ch08

* Table 8.1.1  Monte Carlo results for robust standard error estimates:
*              30 observations, 3 of them with x = 1; the residual standard
*              deviation is 1 for x = 1 and 0.5, 0.85 or 1 for x = 0
import delimited using "$mhe/mc_robust.csv", clear asdouble
sort panel rep i
summarize rep, meanonly
local R = r(max)
local n = 30
local df = `n' - 2
gen double x = i/`n' > .9
gen double a = cond(panel == 1, .5, cond(panel == 2, .15, 0))
gen double y = (1 - a + a*x)*e
tempname sim
tempfile res
postfile `sim' panel b conv hc0 hc1 hc2 hc3 using `res'
forvalues p = 1/3 {
    forvalues r = 1/`R' {
        local f = ((`p' - 1)*`R' + `r' - 1)*`n' + 1
        local l = `f' + `n' - 1
        quietly {
            reg y x in `f'/`l'
            local b = _b[x]
            local conv = _se[x]
            reg y x in `f'/`l', robust
            local hc1 = _se[x]
            * Stata has no HC0 for regress: remove the HC1 df correction
            local hc0 = sqrt(`df'/`n')*_se[x]
            reg y x in `f'/`l', hc2
            local hc2 = _se[x]
            reg y x in `f'/`l', hc3
            local hc3 = _se[x]
        }
        post `sim' (`p') (`b') (`conv') (`hc0') (`hc1') (`hc2') (`hc3')
    }
}
postclose `sim'
use `res', clear
foreach j in 0 1 2 3 {
    gen max`j' = max(conv, hc`j')
}
forvalues p = 1/3 {
    sum b if panel == `p'
    psc ex8_1_1_p`p'_b_mean r(mean)
    psc ex8_1_1_p`p'_b_sd r(sd)
    foreach s in conv hc0 hc1 hc2 hc3 max0 max1 max2 max3 {
        sum `s' if panel == `p'
        psc ex8_1_1_p`p'_`s'_mean r(mean)
        psc ex8_1_1_p`p'_`s'_sd r(sd)
        gen byte rz = normal(abs(b/`s')) > .975 if panel == `p'
        gen byte rt = ttail(`df', abs(b/`s')) <= .025 if panel == `p'
        sum rz
        psc ex8_1_1_p`p'_`s'_rej_z r(mean)
        sum rt
        psc ex8_1_1_p`p'_`s'_rej_t r(mean)
        drop rz rt
    }
}

* Table 8.2.1  Standard errors for class size effects in the STAR data
*              (krueger.do)
do star_prep.do
keep if cs <= 27 & pscore ~= .
keep pscore cs schidkn classid female nwhite
gen n = 1
tempfile temp
save `temp'

reg pscore cs, robust
pex ex8_2_1_robust
local se = _se[cs]
predict r, res
loneway r classid
local rho = r(rho)
psc ex8_2_1_rho_resid `rho'
collapse cs, by(classid)
sum cs
psc ex8_2_1_nclass r(N)
psc ex8_2_1_cs_mean r(mean)
psc ex8_2_1_cs_var r(Var)
local m = 1 + (r(Var)/r(mean) + r(mean) - 1)*`rho'
psc ex8_2_1_moulton_factor `m'
psc ex8_2_1_moulton_hand sqrt(`m')*`se'

use `temp', clear
moulton pscore cs, cluster(classid) moulton
pex ex8_2_1_moulton_param
moulton pscore cs, cluster(classid)
pex ex8_2_1_moulton
reg pscore cs, cluster(classid)
pex ex8_2_1_cluster
brl pscore cs, cluster(classid)
* brl.ado names the constant "constant", so the two terms go out one by one
psc ex8_2_1_brl_b _b[cs]
psc ex8_2_1_brl_se _se[cs]
psc ex8_2_1_brl_se_cons _se[constant]
* (the bootstrap of krueger.do is left out: Stata's and Python's resamples differ)

* two-step: class means on class size, weighted by class size
areg pscore, absorb(classid)
predict hat
gen ry = pscore - hat + _b[_cons]
collapse (mean) ry cs (sum) n, by(classid)
reg ry cs [aw=n]
pex ex8_2_1_group

parity_close
