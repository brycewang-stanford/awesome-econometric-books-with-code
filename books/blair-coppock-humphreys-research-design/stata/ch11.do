* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 11 (ch11.do).
do rd_setup.do
parity_open ch11

* Declaration 11.1: test of a proportion (no continuity correction) and its power
import delimited using "$sim/d11_1.csv", clear asdouble
prtest y == 0.5 if sim == 1
psc ex11_1 r(z)
scalar hits = 0
forvalues s = 1/500 {
    quietly prtest y == 0.5 if sim == `s'
    scalar hits = hits + (r(p) <= 0.05)
}
psc ex11_1_power hits / 500

* Declaration 11.2
import delimited using "$sim/d11_2.csv", clear asdouble
pdiag ex11_2_diag, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)

* Declaration 11.3: power over N x assignment probability
local lp
forvalues k = 1/9 {
    import delimited using "$sim/d11_3_`k'.csv", clear asdouble
    pdiag x, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq) noexport
    local lp `lp' p`k' `=pd_power'
}
pnum ex11_3_power `lp'

* Declaration 11.4: RMSE over x_range of polynomial fits of degree 1 to 6
import delimited using "$sim/d11_4.csv", clear asdouble
forvalues j = 2/6 {
    generate double x`j' = x^`j'
}
matrix E = J(100, 6, .)
forvalues s = 1/100 {
    local rhs x
    forvalues k = 1/6 {
        if `k' > 1 local rhs `rhs' x`k'
        quietly regress y `rhs' if sim == `s' & grid == 0
        quietly predict double p if sim == `s' & grid == 1
        quietly generate double e2 = (p - inq)^2 if sim == `s' & grid == 1
        quietly summarize e2, meanonly
        matrix E[`s', `k'] = sqrt(r(mean))
        drop p e2
    }
}
pnum ex11_4 A1 E[1,1] A2 E[1,2] A3 E[1,3] A4 E[1,4] A5 E[1,5] A6 E[1,6]
mata: st_matrix("M", mean(st_matrix("E")))
pnum ex11_4_diag A1 M[1,1] A2 M[1,2] A3 M[1,3] A4 M[1,4] A5 M[1,5] A6 M[1,6]

* Declaration 11.5: OLS, logit and probit average marginal effects (N = 10)
import delimited using "$sim/d11_5.csv", clear asdouble
pdiag ex11_5_ols_diag, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
bysort sim z: egen double my = mean(y)
bysort sim: egen byte ok = min(my > 0 & my < 1)
quietly summarize sim if ok, meanonly
local first = r(min)
regress y z if sim == `first', vce(hc2)
pex ex11_5_ols
logit y z if sim == `first'
margins, dydx(z)
matrix T = r(table)
pnum ex11_5_logit ame T[1,1] se T[2,1]
probit y z if sim == `first'
margins, dydx(z)
matrix T = r(table)
pnum ex11_5_probit ame T[1,1] se T[2,1]
pdiag ex11_5_logit_diag, cmd(amez logit y z) cond(& ok) term(ame) inq(inq)
pdiag ex11_5_probit_diag, cmd(amez probit y z) cond(& ok) term(ame) inq(inq)

parity_close
