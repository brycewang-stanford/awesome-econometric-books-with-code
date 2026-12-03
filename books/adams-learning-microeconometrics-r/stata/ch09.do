* Adams, Learning Microeconometrics with R -- Chapter 9, panel data (ch09.do).
* The simulated draws are the ones ch09_panel.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch09

* post a subset of the last estimates (by name) and export it
capture program drop pkeep
program define pkeep
    syntax name(name=id), terms(string)
    tempname b V bs Vs
    matrix `b' = e(b)
    matrix `V' = e(V)
    local N = e(N)
    foreach t of local terms {
        local j = colnumb(`b', "`t'")
        matrix `bs' = nullmat(`bs'), `b'[1, `j']
        local idx `idx' `j'
    }
    local k : word count `terms'
    matrix `Vs' = J(`k', `k', 0)
    forvalues r = 1/`k' {
        forvalues c = 1/`k' {
            matrix `Vs'[`r', `c'] = `V'[`: word `r' of `idx'', `: word `c' of `idx'']
        }
    }
    matrix colnames `bs' = `terms'
    matrix colnames `Vs' = `terms'
    matrix rownames `Vs' = `terms'
    ereturn post `bs' `Vs', obs(`N')
    pex `id'
end

capture program drop did
program define did
    args id y1 y2 treat
    foreach v in y2 y1 {
        quietly summarize ``v'' if `treat' == 1
        scalar t`=substr("`v'", 2, 1)' = r(mean)
        quietly summarize ``v'' if `treat' == 0
        scalar c`=substr("`v'", 2, 1)' = r(mean)
    }
    pnum `id' t2 t2 t1 t1 c2 c2 c1 c1 dt t2-t1 dc c2-c1 d2 t2-c2 d1 t1-c1 did (t2-t1)-(c2-c1)
end

* 9.2 first differences
import delimited "$adm/sim/ch09_fd.csv", asdouble clear
gen double x2 = x1 + r2
gen double y1 = -2 + 3*x1 - 4*5 + e1
gen double y2 = -2 + 3*x2 - 4*6 + e2
gen double diffy = y2 - y1
gen double diffx = x2 - x1
regress diffy diffx
pex sec9_2_lm1

* 9.3 difference in differences
gen double treat = rt < 0.5
replace x2 = x1 + treat
replace y2 = -2 + 3*x2 - 4*6 + e2
did sec9_3_did1 y1 y2 treat

* 9.4 Card and Krueger
import delimited "$adm/cardkrueger.csv", varnames(1) clear
destring empft emppt empft2 emppt2, replace force
gen double Y1 = empft + emppt
gen double Y2 = empft2 + emppt2
keep if !missing(Y1, Y2)
gen double nj = state == 1
did sec9_4_did2 Y1 Y2 nj

* 9.5 fixed effects simulation (factor dummies before treat: StatsPAI's term order)
import delimited "$adm/sim/ch09_fe_gamma.csv", asdouble clear
mkmat gamma, matrix(G)
import delimited "$adm/sim/ch09_fe_eps.csv", asdouble clear
gen int t = _n
reshape long e, i(t) j(id)
tempfile eps
save `eps'
import delimited "$adm/sim/ch09_fe.csv", asdouble clear
gen int id = _n
merge 1:m id using `eps', nogenerate
sort id t
gen double tr = treat*(t == 1)
gen double y = alpha + G[t, 1] + e + 3*tr
drop treat
rename tr treat
regress y treat i.t i.id
pkeep sec9_5_lm1, terms(treat)
regress y i.t treat
pex sec9_5_lm2
bysort id: egen double ahat = mean(cond(t > 1, y, .))
gen double y2 = y - ahat
regress y2 i.t treat
pex sec9_5_lm3
regress y i.t if t > 1
pex sec9_5_lm4
predict double res if t > 1, residuals
bysort id: egen double ares = mean(res)
gen double y3 = y - ares
regress y3 i.t treat
pex sec9_5_lm5

* 9.6 NLSY97 panel: name the columns from NLSY97Panel_names.csv
import delimited "$adm/NLSY97Panel_names.csv", varnames(nonames) clear
local K = _N
* only the hours and income columns are needed (other names exceed 32 characters)
forvalues i = 1/`K' {
    if strpos(v1[`i'], "CVC_HOURS_WK_YR_ALL_") == 1 | strpos(v1[`i'], "YINC_1700_") == 1 {
        local nm`i' = v1[`i']
    }
}
import delimited "$adm/NLSY97Panel.csv", varnames(nonames) rowrange(2) asdouble clear
forvalues i = 1/`K' {
    if "`nm`i''" != "" rename v`i' `nm`i''
}
gen long id = _n
forvalues yr = 1997/2014 {
    local i = `yr' - 1996
    local yy = substr("`yr'", 3, 2)
    capture confirm variable CVC_HOURS_WK_YR_ALL_`yy'_XRND
    if !_rc gen double Y`i' = CVC_HOURS_WK_YR_ALL_`yy'_XRND if CVC_HOURS_WK_YR_ALL_`yy'_XRND >= 0
    else gen double Y`i' = .
    capture confirm variable YINC_1700_`yr'
    if !_rc gen double W`i' = YINC_1700_`yr' if YINC_1700_`yr' >= 0
    else gen double W`i' = .
}
* R's three-valued |: TRUE if any part is TRUE, else NA if any part is NA
gen double rate_07 = W11/Y11
gen double p1 = rate_07 < 7.26 if !missing(rate_07)
gen double p2 = W11 == 0 if !missing(W11)
gen double p3 = Y11 == 0 if !missing(Y11)
gen double treat = cond(p1 == 1 | p2 == 1 | p3 == 1, 1, cond(missing(p1, p2, p3), ., 0))
egen double alpha_hat = rowmean(Y1 Y2 Y3 Y4 Y5 Y6 Y7 Y8 Y9 Y10)

* workers better off
quietly summarize YINC_1700_2007 if treat == 1
scalar s_a = r(mean)
quietly summarize CVC_HOURS_WK_YR_ALL_07_XRND if treat == 1
scalar s_c = s_a/r(mean)
quietly summarize YINC_1700_2010 if treat == 1
scalar s_d = r(mean)
quietly summarize CVC_HOURS_WK_YR_ALL_10_XRND if treat == 1
pnum sec9_6_better wage07 s_c gain s_d-s_c*(r(mean)+270)

keep id treat alpha_hat Y1-Y18
reshape long Y, i(id) j(t)
gen double tr = cond(t >= 11, treat, 0)
regress Y tr i.t i.id if id <= 600
pkeep sec9_6_lm1, terms(tr)
gen double y1 = Y - alpha_hat
regress y1 i.t tr
pex sec9_6_lm2
regress Y i.t if t <= 10
gen double coef = _b[_cons] if t == 1
forvalues k = 2/10 {
    replace coef = _b[`k'.t] if t == `k'
}
gen double r0 = Y - coef if t <= 10
bysort id: egen double alpha_hat3 = mean(r0)
gen double y3 = Y - alpha_hat3
regress y3 i.t tr
pex sec9_6_lm4

parity_close
