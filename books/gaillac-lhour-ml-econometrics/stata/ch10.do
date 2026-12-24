* Gaillac and L'Hour, Chapter 10 -- Fisher permutation tests (the draws and the
* 10,000 permutations written by ch10_synthetic_control.py) and the synthetic
* control for California: weights with the regression-based V (synth's default)
* and with the nested search, the placebo study with California's V for every
* state (customV), and the book's confidence intervals by test inversion.
clear
do gl_setup.do
parity_open ch10

* --- Fisher tests. Under Y(1) - Y(0) = C a permutation with k units moved from
* control to treatment has difference in means theta0 + C k (1/n1 + 1/n0).
import delimited using "$gl/sim/ch10_permutations.csv", clear asdouble
tempfile perms
save `perms'
foreach case in effect null {
    import delimited using "$gl/sim/ch10_fisher_`case'.csv", clear asdouble
    quietly summarize y if d == 1
    local m1 = r(mean)
    local n1 = r(N)
    quietly summarize y if d == 0
    local th = `m1' - r(mean)
    local n0 = r(N)
    tempfile base
    save `base'
    use `perms' if case == "`case'", clear
    merge m:1 i using `base', nogenerate
    gen double y1 = y*ds
    gen byte moved = ds*(1 - d)
    collapse (sum) s1 = y1 sy = y k = moved, by(b)
    gen double theta0 = s1/`n1' - (sy - s1)/`n0'
    matrix P = J(1, 61, .)
    forvalues j = 1/61 {
        local C = -3 + .1*(`j' - 1)
        quietly count if abs(theta0 + `C'*k*(1/`n1' + 1/`n0') - `C') > abs(`th' - `C')
        matrix P[1, `j'] = (1 + r(N))/(_N + 1)
    }
    quietly count if abs(theta0) > abs(`th')
    pnum ex10_1_fisher_`case' theta_hat `th' pvalue (1+`r(N)')/(_N+1)
    pmat ex10_1_fisher_`case'_grid P
}

* --- Synthetic California
import delimited using "$gl/sim/ch10_smoking_long.csv", clear asdouble
sort state_id year
tsset state_id year
global pred income retailprice young beercons smoking1988 smoking1980 smoking1975
synth cigsale $pred, trunit(3) trperiod(1989)
matrix W = e(W_weights)
matrix W = W[1..., 2]'
pmat ex10_2_synth_w W
matrix V = vecdiag(e(V_matrix))
mata: st_matrix("V", st_matrix("V") / sum(st_matrix("V")))
pmat ex10_2_synth_v V
psc ex10_2_synth_rmspe el(e(RMSPE), 1, 1)
synth cigsale $pred, trunit(3) trperiod(1989) nested
matrix W = e(W_weights)
matrix W = W[1..., 2]'
pmat ex10_2_nested_w W

* placebo: every state treated in turn with California's V
* synth ..., trunit(`i') trperiod(1989) customV(...) rounds every donor weight
* to three decimals; synthw.ado runs the same solver on the same problem and does
* not round. ex10_3_fit: the sum of the minimized criteria of the 39 fits.
preserve
keep if year == 1988
mkmat $pred, matrix(XP)
restore
matrix WW = J(39, 38, .)
scalar fitsum = 0
forvalues i = 1/39 {
    synthw `i' XP V
    matrix Wi = r(w)
    scalar fitsum = fitsum + r(loss)
    mata: WW = st_matrix("WW"); WW[`i', .] = st_matrix("Wi"); st_matrix("WW", WW)
}
psc ex10_3_fit fitsum

mata:
Y = colshape(st_data(., "cigsale"), 31)
WW = st_matrix("WW")
n = rows(Y)
yrs = (1970..2000)
pre = yrs :< 1989
post = yrs :>= 1989

real colvector others(real scalar i, real colvector v, real scalar n)
{
    return(select(v, (1::n) :!= i))
}

real scalar p_year(real scalar j, real scalar C, real matrix Y, real matrix WW, real colvector theta)
{
    real scalar n, i
    real colvector nw
    n = rows(Y)
    theta = J(n, 1, .)
    for (i = 1; i <= n; i++) {
        nw = Y[., j]
        if (i != 3) {
            nw[i] = nw[i] + C
            nw[3] = nw[3] - C
        }
        theta[i] = nw[i] - others(i, nw, n)' * WW[i, .]'
    }
    return(mean(abs(theta :- C) :>= abs(theta[3] - C)))
}

real scalar p_ratio(real scalar C, real matrix Y, real matrix WW, real rowvector post)
{
    real scalar n, i, j
    real colvector nw, stat
    real rowvector te
    n = rows(Y)
    stat = J(n, 1, .)
    for (i = 1; i <= n; i++) {
        te = J(1, cols(Y), .)
        for (j = 1; j <= cols(Y); j++) {
            nw = Y[., j]
            if (post[j]) {
                if (i != 3) {
                    nw[i] = nw[i] + C
                    nw[3] = nw[3] - C
                }
                te[j] = nw[i] - others(i, nw, n)' * WW[i, .]' - C
            }
            else te[j] = nw[i] - others(i, nw, n)' * WW[i, .]'
        }
        stat[i] = mean(select(te, post)':^2) / mean(select(te, !post)':^2)
    }
    return(mean(stat :>= stat[3]))
}

real scalar pv(real scalar j, real scalar C, real matrix Y, real matrix WW, real rowvector post)
{
    real colvector th
    if (j == 0) return(p_ratio(C, Y, WW, post))
    return(p_year(j, C, Y, WW, th))
}

real rowvector invert(real scalar j, real scalar shi, real scalar ahi, real scalar slo,
                      real scalar blo, real matrix Y, real matrix WW, real rowvector post)
{
    real scalar alpha, eps, a, b, fa, fb, m, fm, p0, up
    alpha = .2
    eps = .01
    b = shi
    while (1) {
        p0 = pv(j, b, Y, WW, post)
        if (p0 < alpha) break
        b = b + (alpha - p0)*eps/(pv(j, b + eps, Y, WW, post) - p0)
    }
    a = ahi
    fa = 1 - alpha
    while (1) {
        m = (a + b)/2
        fm = pv(j, m, Y, WW, post) - alpha
        if (fm*fa > 0) {
            a = m
            fa = fm
        }
        else b = m
        if (abs(b - a) < .001) break
    }
    up = (a + b)/2
    a = slo
    while (1) {
        p0 = pv(j, a, Y, WW, post)
        if (p0 < alpha) break
        a = a + (alpha - p0)*eps/(p0 - pv(j, a - eps, Y, WW, post))
    }
    b = blo
    fb = 1 - alpha
    while (1) {
        m = (a + b)/2
        fm = pv(j, m, Y, WW, post) - alpha
        if (fm*fb > 0) {
            b = m
            fb = fm
        }
        else a = m
        if (abs(b - a) < .001) break
    }
    return(((a + b)/2, up))
}

CF = J(n, 31, .)
for (i = 1; i <= n; i++) {
    CF[i, .] = (WW[i, .] * select(Y, (1::n) :!= i))
}
TE = Y - CF
mspe = rowsum((TE:^2) :* post) / sum(post)
ratio = mspe :/ (rowsum((TE:^2) :* pre) / sum(pre))
st_matrix("MSPE", mspe')
st_matrix("RATIO", ratio')
// states 9, 11, 20 and 31 are fitted exactly and have no unique weights
ids = 1::n
uniq = select(ids, (ids :!= 9) :& (ids :!= 11) :& (ids :!= 20) :& (ids :!= 31))
st_matrix("MSPEU", mspe[uniq]')
st_matrix("RATIOU", ratio[uniq]')
st_numscalar("p_mspe", mean(mspe :>= mspe[3]))
st_numscalar("p_ratio", mean(ratio :>= ratio[3]))
CI = J(1, 0, .)
for (t = 1988; t <= 2000; t++) {
    j = t - 1969
    th = .
    tmp = p_year(j, TE[3, j], Y, WW, th)
    CI = CI, invert(j, max(th), TE[3, j], min(th), TE[3, j], Y, WW, post)
}
st_matrix("CI", CI)
st_matrix("CIG", invert(0, 0, mean(TE[3, .]') - 10, -50, -20, Y, WW, post))
end
pmat ex10_3_mspe MSPE
pmat ex10_3_ratio RATIO
pmat ex10_3_mspe_unique MSPEU
pmat ex10_3_ratio_unique RATIOU
pnum ex10_3_pvalues mspe p_mspe ratio p_ratio
pmat ex10_4_ci_years CI
pnum ex10_4_ci_global lower CIG[1,1] upper CIG[1,2]

parity_close
