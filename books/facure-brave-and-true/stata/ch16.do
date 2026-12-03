* Facure, Chapter 16 -- Regression Discontinuity Design (ch16.do).
clear all
do fb_setup.do
parity_open ch16

fbcsv drinking.csv
replace agecell = agecell - 21
gen threshold = agecell > 0
regress all c.agecell##c.threshold
pex ex16_1
local out
foreach c in all mva suicide {
    regress `c' c.agecell##c.threshold
    pex ex16_2_`c'
    local p = 100*((_b[threshold] + _b[_cons])/_b[_cons] - 1)
    local out `out' `c' `p'
}
pnum ex16_2_pct `out'

gen double w = (abs(agecell) <= 1)*(1 - abs(agecell))
regress all c.agecell##c.threshold [aweight=w]
pex ex16_3
local out
foreach c in all mva suicide {
    regress `c' c.agecell##c.threshold [aweight=w]
    pex ex16_4_`c'
    local p = 100*((_b[threshold] + _b[_cons])/_b[_cons] - 1)
    local out `out' `c' `p'
}
pnum ex16_4_pct `out'

rdrobust all agecell, c(0) h(1)
pnum ex16_5 tau_cl e(tau_cl) se_tau_cl e(se_tau_cl) tau_bc e(tau_bc) se_tau_rb e(se_tau_rb)

fbcsv sheepskin.csv
gen threshold = minscore > 0
gen double w = (abs(minscore) <= 15)*(1 - abs(minscore)/15)*n
regress avgearnings c.minscore##c.threshold [aweight=w]
pex ex16_6
local num = _b[threshold]
regress receivehsd c.minscore##c.threshold [aweight=w]
pex ex16_7
pnum ex16_8 wald `num'/_b[threshold]
rdrobust avgearnings minscore, c(0) fuzzy(receivehsd) h(15) weights(n)
pnum ex16_9 tau_cl e(tau_cl) se_tau_cl e(se_tau_cl) tau_bc e(tau_bc) se_tau_rb e(se_tau_rb)

parity_close
