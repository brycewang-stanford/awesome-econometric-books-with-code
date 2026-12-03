* Ding, Chapter 23 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch23
use "$dd/card1995.dta", clear
local xs exper expersq black south smsa reg661 reg662 reg663 reg664 reg665 reg666 reg667 reg668 smsa66
ivregress 2sls lwage (educ = nearc4) `xs', vce(robust)
pnum sec23_6_tsls est _b[educ] se _se[educ] lower _b[educ]-1.96*_se[educ] upper _b[educ]+1.96*_se[educ]
generate double y_b = .
mata: grid = round(-0.1 :+ (0..500) :/ 1000, 0.001); P = J(1, 501, .)
forvalues k = 1/501 {
    local g = -0.1 + (`k' - 1) / 1000
    quietly replace y_b = lwage - `g' * educ
    quietly regress y_b nearc4 `xs', vce(hc3)
    mata: P[`k'] = 2 * normal(-abs(st_matrix("e(b)")[1] / sqrt(st_matrix("e(V)")[1, 1])))
}
mata: keep = grid[selectindex(P :>= 0.05)]; mx = max(P); st_numscalar("est", grid[selectindex(P :== mx)[1]]); st_numscalar("lo", min(keep)); st_numscalar("hi", max(keep))
pnum sec23_6_far est scalar(est) lower scalar(lo) upper scalar(hi)
parity_close
