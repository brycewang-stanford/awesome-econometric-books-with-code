* Ding, Chapter 6 -- Stata reference run (reads the draws of ch06_rerandomization_regression_adjustment.py).
clear all
do dn_setup.do
parity_open ch06
use "$dd/star.dta", clear
keep if control == 1 | sfsp == 1
summarize GPA_year1, meanonly
generate double y = cond(missing(GPA_year1), r(mean), GPA_year1)
generate double z = sfsp
regress y z, vce(hc2)
pnum sec6_4_neyman estimate _b[z] se _se[z] t _b[z]/_se[z] p 2*normal(-abs(_b[z]/_se[z]))
foreach v in female gpa0 {
    summarize `v'
    generate double c_`v' = (`v' - r(mean)) / r(sd)
}
regress y z c_female c_gpa0 c.z#c.c_female c.z#c.c_gpa0, vce(hc2)
pnum sec6_4_lin estimate _b[z] se _se[z] t _b[z]/_se[z] p 2*normal(-abs(_b[z]/_se[z]))

* the simulation
mata:
X = st_data(., ("c_female", "c_gpa0"))
y = st_data(., "y")
z = st_data(., "z")
n = rows(z); n1 = sum(z); n0 = n - n1
X2 = J(n, 1, 1), X, X:^2
real colvector fitarm(real colvector y, real matrix X2, real colvector w, real scalar sig)
{
    real matrix Xs
    real colvector b, e, ys
    Xs = select(X2, w); ys = select(y, w)
    b = invsym(cross(Xs, Xs)) * cross(Xs, ys)
    e = ys - Xs * b
    sig = sqrt(cross(e, e) / (rows(Xs) - cols(Xs)))
    return(X2 * b)
}
s1 = .; s0 = .
f1 = fitarm(y, X2, z, s1)
f0 = fitarm(y, X2, 1 :- z, s0)
void remsim(string scalar name, real scalar rescale, real colvector f1, real colvector f0,
            real scalar s1, real scalar s0, real matrix X, real scalar n, real scalar n1)
{
    real colvector e1, e0, y1, y0, Y, b, est
    real matrix Zc, Zr, Z, D, R
    real scalar tau, MC, r, j, off
    MC = 2000
    e1 = dn_draws(name, n, 1)
    e0 = dn_draws(name, n, 1, n)
    Zc = dn_draws(name, MC, n, 2*n)
    Zr = dn_draws(name, MC, n, 2*n + MC*n)
    y1 = f1 + e1 * s1 * rescale
    y0 = f0 + e0 * s0 * rescale
    tau = mean(y1 - y0)
    R = J(MC, 4, .)
    for (j = 1; j <= 2; j++) {
        Z = (j == 1 ? Zc : Zr)
        for (r = 1; r <= MC; r++) {
            Y = Z[r, .]' :* y1 + (1 :- Z[r, .]') :* y0
            R[r, 2*j-1] = sum(Z[r, .]' :* Y) / n1 - sum((1 :- Z[r, .]') :* Y) / (n - n1) - tau
            D = J(n, 1, 1), Z[r, .]', X, Z[r, .]' :* X
            b = invsym(cross(D, D)) * cross(D, Y)
            R[r, 2*j] = b[2] - tau
        }
    }
    st_matrix("M", mean(R) \ sqrt(diagonal(variance(R)))')
}
remsim("ch06_10", 0.1, f1, f0, s1, s0, X, n, n1)
end
pnum sec6_4_rem10 cre_N_mean M[1,1] cre_N_sd M[2,1] cre_L_mean M[1,2] cre_L_sd M[2,2] rem_N_mean M[1,3] rem_N_sd M[2,3] rem_L_mean M[1,4] rem_L_sd M[2,4]
mata: remsim("ch06_25", 0.25, f1, f0, s1, s0, X, n, n1)
pnum sec6_4_rem25 cre_N_mean M[1,1] cre_N_sd M[2,1] cre_L_mean M[1,2] cre_L_sd M[2,2] rem_N_mean M[1,3] rem_N_sd M[2,3] rem_L_mean M[1,4] rem_L_sd M[2,4]
parity_close
