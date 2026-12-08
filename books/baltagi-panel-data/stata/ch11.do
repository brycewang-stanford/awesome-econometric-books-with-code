* Baltagi, Chapter 11: limited dependent variables (union membership).
clear all
do bal_setup.do
parity_open ch11

* Table 11.3: dynamic random-effects probit with Wooldridge's correction for
* the initial condition (Vella and Verbeek's union panel, 1981-1987)
import delimited using "$csv/union.csv", clear asdouble
xtset nr year
local x married union_1 union80 marr81 marr82 marr83 marr84 marr85 marr86 marr87 d81 d82 d83 d84 d85 d86
* Stata's default: adaptive Gauss-Hermite quadrature, 12 points
quietly xtprobit union `x', re
pxall ex11_3
psc ex11_3_ll e(ll)
* plain (non-adaptive) Gauss-Hermite quadrature, 12 points
quietly xtprobit union `x', re intmethod(ghermite) intpoints(12)
pxall ex11_3_gh
psc ex11_3_gh_ll e(ll)

parity_close
