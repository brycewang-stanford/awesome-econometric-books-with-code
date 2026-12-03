* Adams, Learning Microeconometrics with R -- Chapter 7, games (ch07.do).
* The simulated draws are the ones ch07_games.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch07

import delimited "$adm/sim/ch07_game.csv", asdouble clear
matrix th = (0.2, 0.8, 0.5, 0.1)
gen double Y = 50 + 20*r0
gen double Yk = Y - ek
replace Yk = 20 if !(Yk > 0)
gen double Yp = max(Y - ep, 0)
gen double Yr = max(Y - er, 0)
gen double Ep_run = 5 - 5*Yr/100
gen double Ep_pass = 5 - 5*Yp/100
gen double Ef3 = 5 - 5*(100 - Yk)/100
gen double Ef4 = 5 - 5*(100 - Y)/100
foreach d in 3 4 {
    gen double V_rr = -(1 - th[1,1])*Ef`d' + th[1,1]*Ep_run
    gen double V_rp = -(1 - th[1,2])*Ef`d' + th[1,2]*Ep_run
    gen double V_pr = -(1 - th[1,3])*Ef`d' + th[1,3]*Ep_pass
    gen double V_pp = -(1 - th[1,4])*Ef`d' + th[1,4]*Ep_pass
    gen double qo`d' = min(max((V_rp - V_rr)/((V_rp - V_rr) + (V_pr - V_pp)), 0), 1)
    gen double qd`d' = min(max((V_pr - V_rr)/((V_pr - V_rr) + (V_rp - V_pp)), 0), 1)
    drop V_*
}
gen double pass3 = r1 < qo3
gen double success3 = r2 < pass3*(th[1,3]*(1 - qd3) + th[1,4]*qd3) + (1 - pass3)*(th[1,1]*(1 - qd3) + th[1,2]*qd3)
gen double pass4 = r3 < qo4
gen double success4 = r4 < pass4*(th[1,3]*(1 - qd4) + th[1,4]*qd4) + (1 - pass4)*(th[1,1]*(1 - qd4) + th[1,2]*qd4)
local cmd pnum sec7_2_game
foreach v in qo3 qd3 qo4 qd4 pass3 pass4 success3 success4 {
    quietly summarize `v'
    scalar m_`v' = r(mean)
    local cmd `cmd' `v' m_`v'
}
`cmd'

import delimited "$adm/sim/ch07_gmm.csv", asdouble clear
gen double y = 2 + 3*x + u
regress y x
pex sec7_3_ols

import delimited "$adm/nls.csv", asdouble clear
destring lwage76, replace force
keep if !missing(lwage76)
gen double exp = age76 - ed76 - 6
gen double exp2 = exp^2/100
regress lwage76 ed76 exp exp2 black reg76r smsa76r smsa66r reg662 reg663 reg664 reg665 reg666 reg667 reg668 reg669
pex sec7_3_schooling

parity_close
