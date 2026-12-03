* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module CM1 (ch06.do). Run ch06_rct.py first: it writes the bootstrap draws,
* the simulated data and the Penn designs to $sim.
clear all
do cml_setup.do
parity_open ch06

capture program drop q7
program define q7, rclass
    * q7 <var> <p>: quantile with linear interpolation (numpy's default)
    args v p
    preserve
    quietly keep if !missing(`v')
    sort `v'
    local h = (_N - 1)*`p' + 1
    local lo = floor(`h')
    local hi = min(`lo' + 1, _N)
    return scalar q = `v'[`lo'] + (`h' - `lo')*(`v'[`hi'] - `v'[`lo'])
    restore
end

* 6.1 vaccine efficacy
capture program drop trial
program define trial
    * trial <id> <NV> <NU> <cases V> <cases U> <draws> <shift> <binomial>
    args id NV NU cv cu draws shift binom
    local RV = `cv'/`NV'
    local RU = `cu'/`NU'
    local vrv = `RV'*(1 - `RV')/`NV'
    local vru = `RU'*(1 - `RU')/`NU'
    local eff = 1e5*(`RV' - `RU')
    local se = 1e5*sqrt(`vrv' + `vru')
    import delimited using "$sim/`draws'.csv", clear asdouble
    if `binom' {
        gen double ve = (ru - rv)/ru
    }
    else {
        gen double rvs = `RV' + zv*sqrt(`vrv') + `shift'
        gen double rus = `RU' + zu*sqrt(`vru') + `shift'
        gen double ve = (rus - rvs)/rus
    }
    q7 ve 0.025
    local q1 = r(q)
    q7 ve 0.975
    local q2 = r(q)
    q7 ve 0.05
    local ve = (`RU' - `RV')/`RU'
    local lo = `eff' - 1.96*`se'
    local up = `eff' + 1.96*`se'
    pnum `id' ve `ve' effect `eff' se `se' lower `lo' upper `up' ve_q025 `q1' ve_q975 `q2' ve_q05 r(q)
end
trial sec6_1_polio 200745 201229 33 115 ch06_polio_draws 0 0
trial sec6_1_pfizer 19965 20172 9 169 ch06_pfizer_draws 0 0
trial sec6_1_pfizer_old 4044 4067 1 19 ch06_pfizer_old_draws 1e-10 0
trial sec6_1_pfizer_old_binom 4044 4067 1 19 ch06_pfizer_old_binom_draws 0 1

* risk ratios: csi <exposed cases> <unexposed cases> <exposed noncases> <unexposed noncases>
csi 9 169 `=19965 - 9' `=20172 - 169'
pnum sec6_1_rr_pfizer rr r(rr) lower r(lb_rr) upper r(ub_rr)
csi 1 19 `=4044 - 1' `=4067 - 19'
pnum sec6_1_rr_pfizer_old rr r(rr) lower r(lb_rr) upper r(ub_rr)

* 6.2 regression adjustment in a simulated experiment
capture program drop tohc0
program define tohc0, eclass
    * rescale the HC1 variance of regress, vce(robust) to HC0
    tempname V
    matrix `V' = e(V)*(e(N) - e(df_m) - 1)/e(N)
    ereturn repost V = `V'
end

import delimited using "$sim/ch06_sim.csv", clear asdouble
quietly summarize z
gen double zdemean = z - r(mean)
regress y d, vce(robust)
tohc0
pex sec6_2_cl
regress y d z, vce(robust)
tohc0
pex sec6_2_cra
regress y d zdemean, vce(robust)
tohc0
pex sec6_2_cra_dm
predict double e_cra, resid
local bz = _b[zdemean]
gen double dz = d*zdemean
regress y d zdemean dz, vce(robust)
pex sec6_2_ira
predict double e_ira, resid
local bz2 = _b[zdemean]
local bdz = _b[dz]
local sed = _se[d]*sqrt((e(N) - e(df_m) - 1)/e(N))
quietly summarize d
local J = 1 - r(mean)
local n = r(N)
gen double s1 = (e_cra*(1 - d)/`J' + zdemean*`bz')^2
gen double s2 = ((e_ira*(1 - d) + `J'*zdemean*`bz2')/`J')^2
gen double h = zdemean*`bdz'
quietly summarize h
local corr = r(Var)*(r(N) - 1)/r(N)/`n'
quietly summarize s1
local a = sqrt(r(mean)/`n')
quietly summarize s2
local b2 = sqrt(`sed'^2 + `corr')
pnum sec6_2_corrected cra_intercept_se `a' ira_d_se `b2' ira_intercept_se sqrt(r(mean)/`n')

* Monte Carlo over 1,000 simulated data sets
import delimited using "$sim/ch06_sim_reps.csv", clear asdouble
gen long row = _n
bysort rep (row): egen double zm = mean(z)
sort row
gen double zdemean = z - zm
gen double dz = d*zdemean
tempname pf
tempfile mc
postfile `pf' double(cl cli cra crai ira irai) using `mc'
forvalues r = 0/999 {
    local rows `=`r'*1000 + 1'/`=`r'*1000 + 1000'
    quietly regress y d in `rows'
    local a1 = _b[d]
    local a2 = _b[_cons]
    quietly regress y d zdemean in `rows'
    local a3 = _b[d]
    local a4 = _b[_cons]
    quietly regress y d zdemean dz in `rows'
    post `pf' (`a1') (`a2') (`a3') (`a4') (_b[d]) (_b[_cons])
}
postclose `pf'
use `mc', clear
local args
foreach p in cl:cl_ate_sd cra:cra_ate_sd ira:ira_ate_sd cli:cl_base_sd crai:cra_base_sd irai:ira_base_sd {
    tokenize `p', parse(":")
    quietly summarize `1'
    local args `args' `3' `=r(sd)*sqrt((r(N) - 1)/r(N))'
}
pnum sec6_2_mc `args'

* 6.3 Pennsylvania bonus experiment: covariate balance (HC1), Holm count
import delimited using "$sim/ch06_penn_balance.csv", clear asdouble
regress t4 b*, vce(robust)
matrix T = r(table)
local names : colnames T
local m = 0
tempname P
matrix `P' = J(1, colsof(T) - 1, .)
forvalues j = 1/`=colsof(T) - 1' {
    local ++m
    matrix `P'[1, `m'] = T[4, `j']
}
preserve
clear
quietly svmat double `P'
quietly xpose, clear
sort v1
local holm = 0
local stop = 0
forvalues i = 1/`=_N' {
    if !`stop' {
        if v1[`i'] > 0.05/(_N - `i' + 1) local stop = 1
        else local ++holm
    }
}
restore
pnum sec6_3_balance k `=colsof(T)' holm_rejections `holm'

* CL, CRA, IRA with HC0 standard errors
import delimited using "$sim/ch06_penn.csv", clear asdouble
regress ly bonus, vce(robust)
tohc0
pex sec6_3_cl
regress ly bonus c*, vce(robust)
local s = _se[bonus]*sqrt((e(N) - e(df_m) - 1)/e(N))
pest sec6_3_cra _b[bonus] `s'
regress ly bonus x* t*, vce(robust)
local b = _b[bonus]
local s = _se[bonus]*sqrt((e(N) - e(df_m) - 1)/e(N))
gen double cate = 0
foreach v of varlist t* {
    quietly replace cate = cate + _b[`v']*`v'
}
quietly summarize cate
local s = sqrt(`s'^2 + r(Var)*(r(N) - 1)/r(N)/r(N))
pest sec6_3_ira `b' `s'
drop cate

* with the rigorous lasso (lassopack scheme, post=False)
quietly summarize bonus
gen double dres = bonus - r(mean)
local keep
foreach v of varlist x* {
    quietly summarize `v'
    if r(sd) > 0 local keep `keep' `v'
}
local keepall `keep'
foreach v of varlist t* {
    quietly summarize `v'
    if r(sd) > 0 local keepall `keepall' `v'
}
quietly rlasso ly `keep', robust lassopsi
predict double yres, resid lasso
regress yres dres, noconstant vce(robust)
local s = _se[dres]*sqrt((e(N) - 1)/e(N))
pest sec6_3_cra_lasso _b[dres] `s'
drop yres
quietly rlasso ly `keepall', robust lassopsi
matrix B = e(beta)
local cn : colnames B
predict double yres, resid lasso
gen double cate = 0
foreach v of local cn {
    if substr("`v'", 1, 1) == "t" quietly replace cate = cate + B[1, colnumb(B, "`v'")]*`v'
}
regress yres dres, noconstant vce(robust)
local b = _b[dres]
local s = _se[dres]*sqrt((e(N) - 1)/e(N))
quietly summarize cate
local s = sqrt(`s'^2 + r(Var)*(r(N) - 1)/r(N)/r(N))
pest sec6_3_ira_lasso `b' `s'

parity_close
