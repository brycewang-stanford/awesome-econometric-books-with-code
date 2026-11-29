* The Effect (2e), Chapter 15: simulation -- Stata reference run of the
* chapter's code. Stata's and NumPy's generators differ, so the draws are made
* by effect_data.py and read by both programs (the book's own draws use
* set seed). The power loop over sample sizes of 10,000-25,000 is left out.
clear all
do effect_setup.do
parity_open ch15

* 15.2  Creating data: one data set of each kind
import delimited using "$fx/sim_ch15_xy.csv", clear asdouble
generate double W = .1*u1
generate X = u2 < .2 + W
generate double Y = 3*X + W + e
regress Y X W
pex ex15_1_xy

import delimited using "$fx/sim_ch15_panel.csv", clear asdouble
generate ID = floor((i - 1)/5)
bysort ID (i): generate double W2 = w2[1]
generate double X = 2*w1 + 1.5*W2 + ex
generate double Y = 3*X + w1 - 2*W2 + ey
regress Y X w1
pex ex15_2_panel

import delimited using "$fx/sim_ch15_xy.csv", clear asdouble
generate double X = u1
generate double Y = 3*X + 5*X*e
regress Y X, robust
pex ex15_3_het

* 15.2  Clustered errors, 200 groups of 5: reg Y X W, repeated
capture program drop clusone
program define clusone, rclass
    syntax [in]
    quietly regress Y X w `in'
    return scalar b = _b[X]
end
import delimited using "$fx/sim_ch15_clus.csv", clear asdouble
sort rep i
generate ID = floor((i - 1)/5)
bysort rep ID (i): generate double C = c[1]
sort rep i
generate double X = 2*w + ex
generate double Y = 3*X + (C + ey)
mcrun clusone, reps(500) n(1000) stats(b)
summarize b
file write pfile "ex15_4_clus,mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n

* 15.3  A new estimator: keep the bottom and top 20% of X
capture program drop tailone
program define tailone, rclass
    syntax [in]
    quietly {
        regress Y x `in' if keep_tail
        return scalar agus = _b[x]
        return scalar se = _se[x]
        regress Y x `in'
        return scalar regular = _b[x]
    }
end
import delimited using "$fx/sim_ch15_tails.csv", clear asdouble
sort rep x
by rep: generate keep_tail = _n <= .2*1000 | _n >= (1 - .2)*1000
generate double Y = 2*x + e
mcrun tailone, reps(500) n(1000) stats(agus se regular)
foreach v in agus se regular {
    summarize `v'
    file write pfile "ex15_5_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
}

* 15.3  Breaking things: omitted W
capture program drop biasone
program define biasone, rclass
    syntax [in]
    quietly regress Y X `in'
    return scalar bias = _b[X] - 5
end
local k = 0
foreach s in "0 0" "0 1" "1 1" ".1 .1" ".5 .1" ".1 .5" {
    local ++k
    tokenize `s'
    import delimited using "$fx/sim_ch15_bias.csv", clear asdouble
    sort rep i
    generate double X = `1'*w + ex
    generate double Y = 5*X + `2'*w + ey
    mcrun biasone, reps(200) n(2000) stats(bias)
    summarize bias
    file write pfile "ex15_6_bias`k',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
}

* 15.4  Power of the girl x training interaction, N = 2,000
capture program drop powerone
program define powerone, rclass
    syntax [in]
    quietly regress Test i.girl##i.Training w `in'
    matrix R = r(table)
    return scalar sig = R[rownumb(R, "pvalue"), colnumb(R, "1.girl#1.Training")] < .05
end
local k = 0
foreach diff in .8 1.6 2.4 3.2 {
    local ++k
    import delimited using "$fx/sim_ch15_power.csv", clear asdouble
    sort rep i
    generate Training = u + .1*w < .5
    generate double Test = 2*Training + `diff'*girl*Training + 4*w + 9*e
    mcrun powerone, reps(500) n(2000) stats(sig)
    summarize sig
    psc ex15_7_power`k' r(mean)
}

* 15.5  The bootstrap (point estimates; the resampled errors are random)
use "$fx/auto.dta", clear
regress price mpg weight
pex ex15_8_auto
parity_close
