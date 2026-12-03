* Facure, Causal Inference in Python, Chapter 8 -- Difference-in-Differences
* (ch08.do). Needs reghdfe and csdid (ssc install reghdfe / csdid / drdid).
clear all
do cip_setup.do
parity_open ch08

* ---- the 2x2 DiD, south region
cipcsv short_offline_mkt_south.csv
egen dt = group(date)
forvalues t = 0/1 {
    forvalues p = 0/1 {
        quietly summarize downloads if treated == `t' & post == `p'
        local m`t'`p' = r(mean)
    }
}
quietly summarize tau if post == 1 & treated == 1
local true = r(mean)
preserve
collapse (mean) downloads (max) treated, by(city post)
reshape wide downloads, i(city) j(post)
gen double delta_y = downloads1 - downloads0
quietly summarize delta_y if treated == 1
local d1 = r(mean)
quietly summarize delta_y if treated == 0
local d0 = r(mean)
restore
local att = `m11' - (`m10' + `m01' - `m00')
local attd = `d1' - `d0'
pnum ex8_1 att `att' true_att `true' att_delta `attd'

* ---- DiD as a regression
preserve
collapse (mean) downloads (max) treated, by(city post)
regress downloads c.treated##c.post
pex ex8_2
regress downloads c.treated#c.post i.city i.post
pcoef ex8_3 treated:post=c.treated#c.post
regress downloads c.treated#c.post i.city i.post, vce(cluster city)
pcoef ex8_7 treated:post=c.treated#c.post
restore
regress downloads c.treated##c.post
pex ex8_4
regress downloads c.treated#c.post i.city i.dt
pcoef ex8_5 treated:post=c.treated#c.post
regress downloads c.treated#c.post i.city i.dt, vce(cluster city)
pcoef ex8_6 treated:post=c.treated#c.post
gen byte tp = treated*post
reghdfe downloads tp, absorb(city dt) vce(cluster city)
pcoef ex8_8 treated:post=tp

* ---- the effect date by date (pre-period plus one date)
levelsof date if dt > 1, local(dates)
foreach d of local dates {
    gen byte p1 = date == "`d'"
    quietly regress downloads c.treated#c.p1 i.city i.dt ///
        if date == "`d'" | (post == 0 & date <= "`d'"), vce(cluster city)
    local term = "d" + subinstr("`d'", "-", "", .)
    file write pfile "ex8_9,`term'," %21.0g (_b[c.treated#c.p1]) "," %21.0g (_se[c.treated#c.p1]) _n
    drop p1
}

* ---- all regions
cipcsv short_offline_mkt_all_regions.csv
egen dt = group(date)
encode region, gen(reg)
regress downloads c.treated#c.post i.city i.dt
pcoef ex8_10 treated:post=c.treated#c.post
regress downloads c.treated#c.post i.city i.dt i.reg
pcoef ex8_11 treated:post=c.treated#c.post
regress downloads c.post##c.treated##i.reg
pcoef ex8_12 post:treated=c.post#c.treated post:treated:C(region)[T.N]=c.post#c.treated#2.reg ///
    post:treated:C(region)[T.S]=c.post#c.treated#3.reg post:treated:C(region)[T.W]=c.post#c.treated#4.reg
quietly levelsof dt
local ndates = r(r)
local num 0
local den 0
forvalues r = 1/4 {
    quietly count if reg == `r'
    local size = r(N)/`ndates'
    local a = _b[c.post#c.treated] + cond(`r' > 1, _b[c.post#c.treated#`r'.reg], 0)
    local num = `num' + `a'*`size'
    local den = `den' + `size'
}
quietly summarize tau if treated*post == 1
local watt = `num'/`den'
pnum ex8_13 true_att r(mean) weighted_att `watt'
regress downloads c.post##(c.treated i.reg)
pcoef ex8_14 treated:post=c.post#c.treated

* the book's doubly robust DiD on city-level changes
preserve
collapse (mean) downloads (max) treated reg, by(city post)
reshape wide downloads, i(city) j(post)
gen double delta_y = downloads1 - downloads0
logit treated i.reg, tol(1e-12) ltol(1e-14) nrtol(1e-14)
pex ex8_15
predict double ps, pr
regress delta_y i.reg
pex ex8_16
predict double y_hat
gen double r = delta_y - y_hat
gen double wc = ps/(1 - ps)
quietly summarize r if treated == 1
local a1 = r(mean)
quietly summarize r [aweight = wc] if treated == 0
local att = `a1' - r(mean)
pnum ex8_17 att `att'
restore

* ---- staggered adoption
cipcsv offline_mkt_staggered.csv
egen dt = group(date)
egen cg = group(cohort)
encode region, gen(reg)
gen byte tp = treated*post
gen int t = daily(date, "YMD") - daily("2021-05-01", "YMD") + 1
gen int g = cond(cohort > "2050", 0, daily(cohort, "YMD") - daily("2021-05-01", "YMD") + 1)

* program: mean of downloads - Yhat(0) over treated post rows of the last model
capture program drop sateffect
program define sateffect
    args id
    predict double xb1, xb
    replace tp = 0
    predict double xb0, xb
    replace tp = treated*post
    gen double eff = downloads - xb0
    quietly summarize tau if post == 1 & treated == 1
    local true = r(mean)
    quietly summarize eff if post == 1 & treated == 1
    pnum `id' true `true' effect r(mean)
    drop xb1 xb0 eff
end

preserve
keep if region == "W"
regress downloads c.treated#c.post i.dt i.city
pcoef ex8_18 treated:post=c.treated#c.post
quietly regress downloads i.cg#i.dt#c.tp i.city i.dt
display "parameters (non-omitted): " e(rank)
sateffect ex8_19

quietly levelsof cohort, local(cohorts)
local never : word 4 of `cohorts'
local num 0
local den 0
forvalues k = 1/3 {
    local c : word `k' of `cohorts'
    gen byte tg = cohort == "`c'"
    gen byte pg = date >= "`c'"
    quietly regress downloads c.tg##c.pg if cohort == "`c'" | cohort == "`never'"
    local term = "g" + subinstr("`c'", "-", "", .)
    file write pfile "ex8_20,`term'," %21.0g (_b[c.tg#c.pg]) "," %21.0g (_se[c.tg#c.pg]) _n
    quietly count if tg == 1 & pg == 1
    local num = `num' + _b[c.tg#c.pg]*r(N)
    local den = `den' + r(N)
    drop tg pg
}
local att = `num'/`den'
pnum ex8_21 att `att'

* Callaway-Sant'Anna (not in the book), simple aggregation
csdid downloads, ivar(city) time(t) gvar(g)
estat simple
matrix b = r(b)
matrix V = r(V)
file write pfile "ex8_23,treated:post," %21.0g (b[1,1]) "," %21.0g (sqrt(V[1,1])) _n
restore

quietly regress downloads i.cg#i.dt#c.tp i.reg#i.dt i.city i.dt
display "parameters (non-omitted): " e(rank)
sateffect ex8_22

parity_close
