* Ding, Chapter 11 -- Stata reference run. The bootstrap resamples are the
* ones ch11_propensity_score.py drew (ch11_boot.bin); the bootstrap logits use
* dn_logit() (Newton's method in Mata), the point estimates Stata's logit.
clear all
do dn_setup.do
parity_open ch11

mata:
// R quantile(type = 7) strata: cut(score, c(0, q, 1), labels = 1:K)
real colvector ps_strata(real colvector e, real scalar K)
{
    real colvector s, q, out
    real scalar n, k, h, lo
    n = rows(e); s = sort(e, 1)
    q = J(K - 1, 1, .)
    for (k = 1; k < K; k++) {
        h = (n - 1) * k / K + 1; lo = floor(h)
        q[k] = s[lo] + (h - lo) * (s[min((lo + 1, n))] - s[lo])
    }
    out = J(n, 1, 1)
    for (k = 1; k < K; k++) out = out + (e :> q[k])
    return(out)
}
// Neyman_SRE(): stratified difference in means and Neyman's standard error
real rowvector neyman_sre(real colvector z, real colvector y, real colvector s)
{
    real scalar k, est, v, nk, n1, n0, m1, m0
    real colvector i
    est = 0; v = 0
    for (k = 1; k <= max(s); k++) {
        i = selectindex(s :== k); nk = rows(i)
        n1 = sum(z[i]); n0 = nk - n1
        m1 = sum(z[i] :* y[i]) / n1; m0 = sum((1 :- z[i]) :* y[i]) / n0
        est = est + nk / rows(z) * (m1 - m0)
        v = v + (nk / rows(z))^2 * (sum(z[i] :* (y[i] :- m1):^2) / (n1 - 1) / n1 +
                                   sum((1 :- z[i]) :* (y[i] :- m0):^2) / (n0 - 1) / n0)
    }
    return((est, sqrt(v)))
}
real rowvector ipw_est(real colvector z, real colvector y, real colvector e)
{
    return((mean(z :* y :/ e - (1 :- z) :* y :/ (1 :- e)),
            mean(z :* y :/ e) / mean(z :/ e) - mean((1 :- z) :* y :/ (1 :- e)) / mean((1 :- z) :/ (1 :- e))))
}
// bootstrap standard errors of HT and Hajek over the shared resamples
real rowvector ipw_boot(real colvector z, real colvector y, real matrix X1, real matrix I,
                        real scalar lo, real scalar hi)
{
    real matrix R
    real colvector i, e
    real scalar b
    R = J(rows(I), 2, .)
    for (b = 1; b <= rows(I); b++) {
        i = I[b, .]'
        e = rowmax((J(rows(i), 1, lo), rowmin((J(rows(i), 1, hi), dn_logit(z[i], X1[i, .])))))
        R[b, .] = ipw_est(z[i], y[i], e)
    }
    return(sqrt(diagonal(variance(R)))')
}
end

use "$dd/nhanes_bmi.dta", clear
local xs age ChildSex black mexam pir200_plus WIC Food_Stamp fsdchbi AnyIns RefSex RefAge
foreach v of local xs {
    quietly summarize `v'
    quietly replace `v' = (`v' - r(mean)) / r(sd)
}
rename School_meal z
rename BMI y

* 11.1.3 regression estimators, HC3
quietly regress y z, vce(hc3)
pnum sec11_1_naive est _b[z] se _se[z]
quietly regress y z `xs', vce(hc3)
pnum sec11_1_fisher est _b[z] se _se[z]
quietly regress y z `xs' c.z#c.(`xs'), vce(hc3)
pnum sec11_1_lin est _b[z] se _se[z]

* propensity score stratification
logit z `xs'
predict double ps, pr
mata: z = st_data(., "z"); y = st_data(., "y"); e = st_data(., "ps"); X = st_data(., tokens(st_local("xs")))
mata: S = J(2, 5, .); KK = (5, 10, 20, 50, 80)
mata: for (j = 1; j <= 5; j++) S[., j] = neyman_sre(z, y, ps_strata(e, KK[j]))'
mata: st_matrix("S", S)
pnum sec11_1_strata est5 S[1,1] se5 S[2,1] est10 S[1,2] se10 S[2,2] est20 S[1,3] se20 S[2,3] est50 S[1,4] se50 S[2,4] est80 S[1,5]

* 11.2.4 IPW with truncated propensity scores, bootstrap over the shared resamples
mata: n = rows(z); X1 = (J(n, 1, 1), X); I = dn_draws("ch11_boot", 500, n) :+ 1
foreach t in 0 01 05 1 {
    local lo = real("0.`t'")
    mata: et = rowmax((J(n, 1, `lo'), rowmin((J(n, 1, 1 - `lo'), e))))
    mata: P = ipw_est(z, y, et); SE = ipw_boot(z, y, X1, I, `lo', 1 - `lo')
    mata: st_numscalar("ht", P[1]); st_numscalar("hj", P[2]); st_numscalar("sht", SE[1]); st_numscalar("shj", SE[2])
    local lab = cond("`t'" == "0", "trunc0", "trunc`t'")
    pnum sec11_2_`lab' ht ht ht_se sht hajek hj hajek_se shj
}
* Stata's own IPW estimator is the Hajek one
teffects ipw (y) (z `xs', logit), ate
display "teffects ipw: " _b[ATE:r1vs0.z]

* 11.3.2 balance checks
mata: BS = J(11, 2, .); BH = J(11, 2, .)
mata: s5 = ps_strata(e, 5)
mata: for (j = 1; j <= 11; j++) { BS[j, .] = neyman_sre(z, X[., j], s5); BH[j, 1] = ipw_est(z, X[., j], e)[2]; BH[j, 2] = ipw_boot(z, X[., j], X1, I, 0, 1)[2]; }
mata: st_matrix("BS", BS); st_matrix("BH", BH)
foreach m in strata_est strata_se hajek_est hajek_se {
    local M = cond(strpos("`m'", "strata"), "BS", "BH")
    local c = cond(strpos("`m'", "_se"), 2, 1)
    local args
    forvalues j = 1/11 {
        local args `args' x`j' `M'[`j',`c']
    }
    pnum sec11_3_bal_`m' `args'
}
parity_close
