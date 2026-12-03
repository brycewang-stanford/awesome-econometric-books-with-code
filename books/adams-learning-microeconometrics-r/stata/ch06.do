* Adams, Learning Microeconometrics with R -- Chapter 6, demand with IV (ch06.do).
* The simulated draws are the ones ch06_demand_iv.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch06

import delimited "$adm/sim/ch06_hotelling.csv", asdouble clear
scalar beta = 0.25
gen double v1 = 3 + ev
gen double cL1 = 3 + ecl
gen double cR1 = 9 + ecr
gen double pL1 = (v1 + 1 + beta*cR1 + 2*beta*cL1)/(3*beta)
gen double pR1 = (-v1 - 1 + beta*cL1 + 2*beta*cR1)/(3*beta)
gen double xL1 = (v1 + 1 - beta*pL1 + beta*pR1)/2
keep if pL1 > 0 & pR1 > 0 & xL1 > 0 & xL1 < 1
gen double dc = cL1 - cR1
gen double dp = pL1 - pR1

regress xL1 dc
pex sec6_3_lm1
scalar rf = _b[dc]
regress dp dc
pex sec6_3_lm2
pnum sec6_3_wald ratio rf/_b[dc]

regress xL1 pL1 pR1
pex sec6_3_ols
* In the equilibrium pL1 + pR1 = cL1 + cR1 exactly, so ivregress's
* collinearity check over all of (pL1 pR1 cL1 cR1) drops cR1 and declares
* the equation not identified, although Z'X is invertible. The 2SLS
* estimates and the variance of ivregress, small (e'e/(N-k)) by hand:
mata:
y = st_data(., "xL1")
X = st_data(., ("pL1", "pR1")), J(rows(y), 1, 1)
Z = st_data(., ("cL1", "cR1")), J(rows(y), 1, 1)
b = lusolve(Z'X, Z'y)
e = y - X*b
V = (e'e/(rows(y) - 3))*luinv(Z'X)*(Z'Z)*luinv(X'Z)
st_matrix("b", b'); st_matrix("V", V)
end
matrix colnames b = pL1 pR1 _cons
matrix colnames V = pL1 pR1 _cons
matrix rownames V = pL1 pR1 _cons
ereturn post b V, obs(`=_N')
pex sec6_3_iv

regress pL1 v1
pex sec6_3_lm_v
pnum sec6_3_beta beta_hat 1/(3*_b[v1]) effect -1/(6*_b[v1])

parity_close
