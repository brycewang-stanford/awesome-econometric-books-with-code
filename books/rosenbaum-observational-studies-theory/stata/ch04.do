* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* Section 4.3: an elementary match (ch04.do).  Table 4.3 is computed on the
* matched sample that ch04_elementary_match.py writes to $derived.
clear all
do itos_setup.do
parity_open ch04

import delimited using "$csv/binge.csv", clear asdouble case(preserve)
foreach g in B N P {
    quietly count if AlcGroup == "`g'"
    pnum ex4_3_counts n_`g' r(N)
}
local j = 0
foreach c in "(0,29.5]" "(29.5,44.5]" "(44.5,59.5]" "(59.5,200]" {
    local ++j
    foreach g in B N P {
        quietly count if AlcGroup == "`g'" & ageC == "`c'"
        pnum ex4_3_counts age`j'_`g' r(N)
    }
}
local j = 0
foreach c in Everyday SomeDays No {
    local ++j
    foreach g in B N P {
        quietly count if AlcGroup == "`g'" & smokenowf == "`c'"
        pnum ex4_3_counts smoke`j'_`g' r(N)
    }
}

* propensity score, B against N
keep if inlist(AlcGroup, "B", "N")
generate z = AlcGroup == "B"
logit z age female education smokenow smokeQuit bpRX bmi vigor waisthip
pex ex4_3_ps

* Table 4.3: Welch t-tests in the matched sample
import delimited using "$derived/match43.csv", clear asdouble case(preserve)
foreach v in age female education bmi waisthip vigor smokenow smokeQuit bpRX p {
    quietly ttest `v', by(z) unequal
    pnum ex4_3_tab `v' r(p)
}

parity_close
