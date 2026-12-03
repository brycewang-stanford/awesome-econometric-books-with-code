* Ding, Chapter 13 -- Stata reference run (ATT). Bootstrap over the resamples
* drawn by ch13_att.py (ch13_boot.bin); point estimates of the untruncated
* version with regress and teffects ra / ipw / aipw, atet.
clear all
do dn_setup.do
parity_open ch13

mata:
real rowvector att_est(real colvector z, real colvector y, real matrix X1, real scalar upper)
{
    real colvector e, o, m0, b
    real scalar n, n1, reg, y1
    n = rows(z); n1 = sum(z)
    e = rowmin((J(n, 1, upper), dn_logit(z, X1)))
    o = e :/ (1 :- e)
    m0 = dn_olsfit(y, X1, 1 :- z)
    b = invsym(cross((X1, z), (X1, z))) * cross((X1, z), y)
    y1 = sum(z :* y) / n1
    reg = y1 - sum(z :* m0) / n1
    return((b[cols(X1) + 1], reg, y1 - mean(o :* (1 :- z) :* y) * n / n1,
            y1 - mean(o :* (1 :- z) :* y) / mean(o :* (1 :- z)),
            reg - mean(o :* (1 :- z) :* (y - m0)) * n / n1))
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
regress y z `xs'
scalar t_reg0 = _b[z]
teffects ra (y `xs') (z), atet
scalar t_reg = _b[ATET:r1vs0.z]
teffects ipw (y) (z `xs', logit), atet
scalar t_hajek = _b[ATET:r1vs0.z]
* teffects aipw has no atet option: DR is computed in Mata
mata: z = st_data(., "z"); y = st_data(., "y"); n = rows(z)
mata: X1 = (J(n, 1, 1), st_data(., tokens(st_local("xs")))); I = dn_draws("ch13_boot", 1000, n) :+ 1
foreach lab in full trunc {
    local up = cond("`lab'" == "full", 1, 0.9)
    mata: P = att_est(z, y, X1, `up'); R = J(rows(I), 5, .)
    mata: for (b = 1; b <= rows(I); b++) R[b, .] = att_est(z[I[b, .]'], y[I[b, .]'], X1[I[b, .]', .], `up')
    mata: SE = sqrt(diagonal(variance(R)))'; st_matrix("P", P); st_matrix("SE", SE)
    matrix list P
    if "`lab'" == "full" {
        display "Stata commands: " t_reg0 " " t_reg " " t_hajek
        matrix P[1, 1] = t_reg0
        matrix P[1, 2] = t_reg
        matrix P[1, 4] = t_hajek
    }
    pnum sec13_3_`lab' reg0 P[1,1] reg P[1,2] HT P[1,3] Hajek P[1,4] DR P[1,5] reg0_se SE[1,1] reg_se SE[1,2] HT_se SE[1,3] Hajek_se SE[1,4] DR_se SE[1,5]
}
parity_close
