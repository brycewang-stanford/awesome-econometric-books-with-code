* Ding, Chapter 24 -- Stata reference run. 2SLS with the book's HC2
* standard error (leverages of the second-stage design (1, Dhat, left, right),
* residuals Y - (1, D, left, right) b) in Mata.
clear all
do dn_setup.do
parity_open ch24
mata:
real rowvector tsls_hc2(real colvector y, real colvector d, real colvector z, real matrix W)
{
    real matrix X, Xh, XXi, V
    real colvector b, e, h
    X = J(rows(y), 1, 1), d, W
    Xh = J(rows(y), 1, 1), dn_olsfit(d, (J(rows(y), 1, 1), z, W), J(rows(y), 1, 1)), W
    XXi = invsym(cross(Xh, Xh))
    b = XXi * cross(Xh, y)
    e = y - X * b
    h = rowsum((Xh * XXi) :* Xh)
    V = XXi * cross(Xh, e:^2 :/ (1 :- h), Xh) * XXi
    return((b[2], sqrt(V[2, 2])))
}
end

program define frd_by_h
    syntax, y(name) d(name) z(name) run(name) hs(numlist) tag(string)
    local ae
    local as
    local k = 0
    foreach h of local hs {
        local ++k
        mata: s = selectindex(abs(st_data(., "`run'")) :<= `h' + 1e-12); r = tsls_hc2(st_data(s, "`y'"), st_data(s, "`d'"), st_data(s, "`z'"), st_data(s, ("left", "right"))); st_local("b", strofreal(r[1], "%21.17g")); st_local("s", strofreal(r[2], "%21.17g"))
        local ae `ae' h`k' `b'
        local as `as' h`k' `s'
    }
    pnum sec24_3_`tag'_est `ae'
    pnum sec24_3_`tag'_se `as'
end

use "$dd/indianroad.dta", clear
generate double runv = left + right
frd_by_h, y(occupation_index_andrsn) d(r2012) z(t) run(runv) hs(10/80) tag(india)
rdrobust occupation_index_andrsn runv, fuzzy(r2012)
pnum sec24_3_india_rdrobust est e(tau_cl) est_bc e(tau_bc) se e(se_tau_cl) se_robust e(se_tau_rb) h e(h_l)

use "$dd/italy.dta", clear
generate double left = min(rv0, 0)
generate double right = max(rv0, 0)
frd_by_h, y(outcome) d(D) z(Z) run(rv0) hs(0.1(0.01)1) tag(italy)
rdrobust outcome rv0, fuzzy(D)
pnum sec24_3_italy_rdrobust est e(tau_cl) est_bc e(tau_bc) se e(se_tau_cl) se_robust e(se_tau_rb) h e(h_l)
parity_close
