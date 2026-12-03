* ISLP, lab of Chapter 13 (multiple testing) -- Stata reference run (ch13.do).
* The simulated samples of 13.6.1 are the chapter script's draws ($isl/draws).
clear all
do isl_setup.do
parity_open ch13

mata:
// p-value adjustments of statsmodels' multipletests
real colvector padj(real colvector p, string scalar method)
{
    real colvector o, ps, a, out
    real scalar m, i
    m = rows(p)
    if (method == "bonferroni") return(rowmin((p * m, J(m, 1, 1))))
    o = order(p, 1)
    ps = p[o]
    a = J(m, 1, .)
    if (method == "holm") {
        for (i = 1; i <= m; i++) a[i] = (m - i + 1) * ps[i]
        for (i = 2; i <= m; i++) a[i] = max((a[i], a[i - 1]))
    }
    else {
        for (i = 1; i <= m; i++) a[i] = m / i * ps[i]
        for (i = m - 1; i >= 1; i--) a[i] = min((a[i], a[i + 1]))
    }
    a = rowmin((a, J(m, 1, 1)))
    out = J(m, 1, .)
    out[o] = a
    return(out)
}
end

* --- 13.6.1: 100 one-sample t-tests, twice
foreach f in mean05 mean1 {
    import delimited using "$isl/draws/ttests_`f'.csv", clear
    local rt 0
    local rf 0
    local kt 0
    local kf 0
    forvalues j = 1/100 {
        quietly ttest x`j' == 0
        if `j' == 1 & "`f'" == "mean05" psc sec13_6_1_first r(p)
        local null = `j' > 50
        if r(p) < 0.05 {
            if `null' local ++rt
            else local ++rf
        }
        else {
            if `null' local ++kt
            else local ++kf
        }
    }
    local id = cond("`f'" == "mean05", "sec13_6_1_table05", "sec13_6_1_table1")
    pnum `id' reject_H0true `rt' reject_H0false `rf' keep_H0true `kt' keep_H0false `kf'
}

* --- 13.6.2: five managers, Bonferroni and Holm, paired test, Tukey
use "$isl/Fund.dta", clear
matrix P = J(5, 1, .)
forvalues j = 1/5 {
    quietly ttest Manager`j' == 0
    matrix P[`j', 1] = r(p)
}
mata: p = st_matrix("P"); st_matrix("PB", padj(p, "bonferroni")); st_matrix("PH", padj(p, "holm"))
foreach m in P PB PH {
    local args
    forvalues j = 1/5 {
        local args `args' manager`j' `m'[`j',1]
    }
    local id = cond("`m'" == "P", "sec13_6_2_pvalues", cond("`m'" == "PB", "sec13_6_2_bonferroni", "sec13_6_2_holm"))
    pnum `id' `args'
}
ttest Manager1 == Manager2
pnum sec13_6_2_paired t r(t) p r(p)

* all 2,000 managers: Benjamini-Hochberg
matrix PA = J(2000, 1, .)
forvalues j = 1/2000 {
    quietly ttest Manager`j' == 0
    matrix PA[`j', 1] = r(p)
}
mata: p = st_matrix("PA"); q = padj(p, "fdr_bh"); st_matrix("Q", q); st_numscalar("nq", sum(q :<= 0.1)); st_numscalar("nb", sum(p :<= 0.1 / 2000))
local args
forvalues j = 1/10 {
    local args `args' q`j' Q[`j',1]
}
pnum sec13_6_3_qvalues `args' n_q_le_0_1 nq n_bonf nb

keep Manager1-Manager5
generate long obs = _n
reshape long Manager, i(obs) j(manager)
rename Manager returns
pwmean returns, over(manager) mcompare(tukey) effects
matrix T = r(table_vs)
matrix list T
local args
local argp
local c 0
forvalues a = 1/5 {
    forvalues b = `=`a'+1'/5 {
        local ++c
        local args `args' `a'vs`b' T[1,`c']
        local argp `argp' `a'vs`b' T[4,`c']
    }
}
pnum sec13_6_2_tukey_diff `args'
pnum sec13_6_2_tukey_p `argp'

* --- 13.6.4: Khan gene 11, classes 2 and 4
import delimited using "$isl/draws/khan_g0011.csv", clear
ttest g0011, by(y)
pnum sec13_6_4_ttest t r(t) p r(p)
permute y t = r(t), reps(10000) seed(13) nodots: ttest g0011, by(y)

matrix PP = r(p_twosided)
psc sec13_6_4_permutation_p PP[1,1]

parity_close
