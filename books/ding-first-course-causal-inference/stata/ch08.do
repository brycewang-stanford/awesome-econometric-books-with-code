* Ding, Chapter 8 -- Stata reference run. The FRT p-values use Stata's own
* random permutations (jumble() in Mata), 50,000 per analysis.
clear all
do dn_setup.do
parity_open ch08
set seed 8

mata:
// Neyman and Lin estimates with HC2 variances; Lin's design is 1, z, x, z*x with x
// standardised in the sample; invsym() drops the interaction when it is aliased
real rowvector crestat(real colvector z, real colvector y, real colvector x)
{
    real colvector b, xs
    real matrix V
    real scalar n1, n0, m1, m0, v1, v0
    n1 = sum(z); n0 = rows(z) - n1
    m1 = sum(z :* y) / n1; m0 = sum((1 :- z) :* y) / n0
    v1 = sum(z :* (y :- m1):^2) / (n1 - 1); v0 = sum((1 :- z) :* (y :- m0):^2) / (n0 - 1)
    xs = (x :- mean(x)) / sqrt(variance(x))
    b = .; V = .
    dn_ols(y, (J(rows(z), 1, 1), z, xs, z :* xs), "hc2", b, V)
    return((m1 - m0, v1 / n1 + v0 / n0, b[2], V[2, 2], rows(z)))
}
// FRT p-values of the two t statistics over MC permutations within blocks
real rowvector frt(real colvector z, real colvector y, real colvector x, real colvector blk, real scalar MC)
{
    real matrix S, P
    real rowvector obs, t
    real colvector zp, idx
    real scalar r, k, K, cn, cl, nn
    K = max(blk)
    S = J(K, 5, .)
    for (k = 1; k <= K; k++) {
        idx = selectindex(blk :== k)
        S[k, .] = crestat(z[idx], y[idx], x[idx])
    }
    nn = sum(S[., 5])
    obs = (sum(S[., 1] :* S[., 5]) / sqrt(sum(S[., 2] :* S[., 5]:^2)),
           sum(S[., 3] :* S[., 5]) / sqrt(sum(S[., 4] :* S[., 5]:^2)))
    cn = 0; cl = 0
    for (r = 1; r <= MC; r++) {
        for (k = 1; k <= K; k++) {
            idx = selectindex(blk :== k)
            zp = jumble(z[idx])
            S[k, .] = crestat(zp, y[idx], x[idx])
        }
        t = (sum(S[., 1] :* S[., 5]) / sqrt(sum(S[., 2] :* S[., 5]:^2)),
             sum(S[., 3] :* S[., 5]) / sqrt(sum(S[., 4] :* S[., 5]:^2)))
        cn = cn + (abs(t[1]) >= abs(obs[1]) - 1e-10); cl = cl + (abs(t[2]) >= abs(obs[2]) - 1e-10)
    }
    return((cn / MC, cl / MC))
}
end

use "$dd/chong.dta", clear
generate double y = gradesq34
generate double x = anemic_base_re == "Yes"
foreach arm in soccer physician {
    preserve
    if "`arm'" == "soccer" {
        keep if treatment != "Physician"
        generate double z = treatment == "Soccer Player"
    }
    else {
        keep if treatment != "Soccer Player"
        generate double z = treatment == "Physician"
    }
    forvalues k = 1/5 {
        quietly regress y z if class_level == `k', vce(hc2)
        local en = _b[z]
        local sn = _se[z]
        quietly summarize x if class_level == `k'
        local mx = r(mean)
        local sx = r(sd)
        capture drop cx
        generate double cx = (x - `mx') / `sx' if class_level == `k'
        quietly regress y z cx c.z#c.cx if class_level == `k', vce(hc2)
        pnum sec8_5_`arm'`k' est_n `en' se_n `sn' p_n 2*normal(-abs(`en'/`sn')) est_l _b[z] se_l _se[z] p_l 2*normal(-abs(_b[z]/_se[z]))
        mata: sel = selectindex(st_data(., "class_level") :== `k')
        mata: p = frt(st_data(sel, "z"), st_data(sel, "y"), st_data(sel, "x"), J(rows(sel), 1, 1), 50000)
        mata: st_numscalar("pn", p[1]); st_numscalar("pl", p[2])
        psc sec8_5_`arm'`k'_frt_n pn
        psc sec8_5_`arm'`k'_frt_l pl
    }
    * pooled analysis of the stratified experiment
    mata: S = J(5, 5, .)
    forvalues k = 1/5 {
        mata: sel = selectindex(st_data(., "class_level") :== `k')
        mata: S[`k', .] = crestat(st_data(sel, "z"), st_data(sel, "y"), st_data(sel, "x"))
    }
    mata: nn = sum(S[., 5]); en = sum(S[., 1] :* S[., 5]) / nn; sn = sqrt(sum(S[., 2] :* S[., 5]:^2)) / nn
    mata: el = sum(S[., 3] :* S[., 5]) / nn; sl = sqrt(sum(S[., 4] :* S[., 5]:^2)) / nn
    mata: st_numscalar("en", en); st_numscalar("sn", sn); st_numscalar("el", el); st_numscalar("sl", sl)
    pnum sec8_5_`arm'_sre est_n en se_n sn p_n 2*normal(-abs(en/sn)) est_l el se_l sl p_l 2*normal(-abs(el/sl))
    mata: p = frt(st_data(., "z"), st_data(., "y"), st_data(., "x"), st_data(., "class_level"), 50000)
    mata: st_numscalar("pn", p[1]); st_numscalar("pl", p[2])
    psc sec8_5_`arm'_sre_frt_n pn
    psc sec8_5_`arm'_sre_frt_l pl
    restore
}
parity_close
