* Rosenbaum, Design of Observational Studies, Section 19.2 and the hcyst /
* periodontal help pages (U-statistics). Needs rbounds (SSC).
clear all
do dos_setup.do
parity_open ch19

import delimited using "$csv/hcyst.csv", clear asdouble
local args
foreach z in 1 0 {
    foreach v in female age black education povertyr bmi p {
        quietly summarize `v' if z == `z'
        local args `args' `v'_`z' `=r(mean)'
    }
}
pnum ex19_2_hcyst_means `args'

* pairs: smoker and first control of each matched triple
gen long ind = mod(_n - 1, 3) + 1
keep if ind != 3
gen double lhcy = log(homocysteine)
pairdiff lhcy z y
rbounds y, gamma(1 1.53)
prb ex19_2_hcyst_senwilcox
psenu ex19_2_hcyst_u545 y 5 4 5 1.53
psenu ex19_2_hcyst_u878 y 8 7 8 1.53 1.7
pnum ex19_2_hcyst_amplify g153_2 (1.53*2-1)/(2-1.53) g153_3 (1.53*3-1)/(3-1.53) ///
    g17_2 (1.7*2-1)/(2-1.7) g17_3 (1.7*3-1)/(3-1.7) ///
    g175_2 (1.75*2-1)/(2-1.75) g175_3 (1.75*3-1)/(3-1.75) g175_10 (1.75*10-1)/(10-1.75)

import delimited using "$csv/periodontal.csv", clear asdouble
pairdiff pcteither z yp
rbounds yp, gamma(1 2.76)
* rbounds ranks |d| stored as float for its statistic (rbrktst: gen without
* double), which ties two pairs of distinct differences here and moves sig+
* at Gamma = 2.76 from .049259 (R, StatsPAI) to .049280; the bound is
* compared from psenw, which ranks in double precision.
prb ex19_2_perio_senwilcox sigp_2
psenw ex19_2_perio_senwilcox_p yp 1 2.76
psenu ex19_2_perio_u545 yp 5 4 5 2.77
psenu ex19_2_perio_u868 yp 8 6 8 2.77 3.5
parity_close
