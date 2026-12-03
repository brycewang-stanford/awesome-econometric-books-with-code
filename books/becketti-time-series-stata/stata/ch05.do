* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 5 --
* autocorrelated disturbances: ar1-1.do and the simulations ar1-mdl1.do,
* ar1-mdl2.do, ar1-mdl3.do. The simulated data are NumPy draws written by
* ch05_autocorrelated_disturbances.py (run it first).
clear all
do bk_setup.do
parity_open ch05

capture program drop pchi
program define pchi
    * pchi <id>: chi2 and p of estat durbinalt / bgodfrey (first lag order)
    args id
    matrix C = r(chi2)
    matrix P = r(p)
    pnum `id' chi2 C[1,1] p P[1,1]
end

* 5.1  ar1-1.do
use "$ITSUS_DATA/monthly", clear
keep date fncc30 pmms30
keep if fncc30!=. & pmms30!=.
tsset date
generate pssp30 = 100 * (pmms30 - fncc30)
foreach v in pmms30 fncc30 D.pmms30 D.fncc30 pssp30 {
    quietly summarize `v'
    local n = subinstr("`v'", ".", "_", .)
    pnum sec5_1_summ count_`n' r(N) mean_`n' r(mean) std_`n' r(sd)
}
runtest pssp30
pnum sec5_1_runtest runs r(n_runs) n r(N) z r(z) p r(p)
regress pmms30 fncc30
pex sec5_1_ols
estat dwatson
psc sec5_1_dw r(dw)
estat durbinalt
pchi sec5_1_durbinalt
estat bgodfrey
pchi sec5_1_bgodfrey
newey pmms30 fncc30, lag(1)
pex sec5_1_newey
regress pmms30 L.pmms30 fncc30 L.fncc30
pex sec5_1_transform
estat durbinalt
pchi sec5_1_transform_durbinalt
nl (pmms30 = ({b0}*(1-{rho})) + {rho}*L.pmms30 + {b1}*fncc30 - {b1}*{rho}*L.fncc30) in 2/l
pall sec5_1_nl
prais pmms30 fncc30
pex sec5_1_prais

* 5.2  ar1-mdl1.do
import delimited using "$sim/ar1_mdl1.csv", clear asdouble
tsset t
regress y x
pex sec5_2_ols
estat durbinalt
pchi sec5_2_ols_durbinalt
newey y x, lag(1)
pex sec5_2_newey
estat durbinalt, force
pchi sec5_2_newey_durbinalt
regress y L.y x L.x
pex sec5_2_transform
estat durbinalt
pchi sec5_2_transform_durbinalt
nlcom _b[_cons]/(1-_b[L.y])
pnl sec5_2_nlcom_b0
nlcom (rho1: _b[L.y]) (rho2: -_b[L.x]/_b[x]), post
pnl sec5_2_nlcom_rho
test _b[rho1] = _b[rho2]
psc sec5_2_test_rho r(chi2)
nl (y = ({b0}*(1-{rho})) + {rho}*L.y + {b1}*x - {b1}*{rho}*L.x) in 2/l
pall sec5_2_nl
prais y x
pex sec5_2_prais
corc y x
pex sec5_2_corc

* 5.3  ar1-mdl2.do
import delimited using "$sim/ar1_mdl2.csv", clear asdouble
tsset t
regress y L.y x
pex sec5_3_ols
estat durbinalt
pchi sec5_3_ols_durbinalt
newey y L.y x, lag(1)
pex sec5_3_newey
estat durbinalt, force
pchi sec5_3_newey_durbinalt
regress y L.y L2.y x L.x
pex sec5_3_transform
estat durbinalt
pchi sec5_3_transform_durbinalt
nl (y = ({b0}*(1-{rho})) + ({rho}+{alpha})*L.y - {rho}*{alpha}*L2.y + {b1}*x - {b1}*{rho}*L.x) in 3/l
pall sec5_3_nl

* 5.4  ar1-mdl3.do
import delimited using "$sim/ar1_mdl3.csv", clear asdouble
tsset t
regress y L.y x
pex sec5_4_ols
estat durbinalt
pchi sec5_4_ols_durbinalt
newey y L.y x, lag(1)
pex sec5_4_newey
estat durbinalt, force
pchi sec5_4_newey_durbinalt
regress L(0/2).y L(0/1).x
pex sec5_4_transform
estat durbinalt
pchi sec5_4_transform_durbinalt
nl (y = ({rho}+{alpha})*L.y - {rho}*{alpha}*L2.y + (1-{rho})*{b0} + {b1}*x - {rho}*{b1}*L.x) in 3/l
pall sec5_4_nl
ivregress liml y x (L.y = L.x)
pex sec5_4_liml
ivregress gmm y x (L.y = L.x), wmatrix(hac bartlett 1)
pex sec5_4_gmm_hac
ivregress gmm y x (L.y = L.x), wmatrix(hac bartlett opt)

parity_close
