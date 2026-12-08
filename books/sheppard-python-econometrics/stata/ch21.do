* Sheppard, Chapter 21 (ch21.do): statsmodels -- OLS with classical and HC0
* standard errors, a binomial GLM and a seasonal AR model.
clear all
do pye_setup.do
parity_open ch21

* ---- statecrime: OLS ----
pye_use statecrime
regress murder urban poverty hs_grad single
pex sec21_1_ols
* HC0: robust standard errors without the n/(n-k) factor
ivregress 2sls murder urban poverty hs_grad single, vce(robust)
pex sec21_1_ols_hc0
regress murder urban single
pex sec21_1_formula
regress murder urban single hs_grad
pex sec21_1_formula_hs

* ---- star98: binomial GLM of a fraction ----
pye_use star98
generate double SUCCESS = NABOVE / (NABOVE + NBELOW)
glm SUCCESS LOWINC PERASIAN PERBLACK PERHISP PCTCHRT PCTYRRND, family(binomial) link(logit)
pex sec21_2_glm
pnum sec21_2_glm_fit deviance e(deviance) pearson e(deviance_p)

* ---- sunspots: AR(1) of the 13-year seasonal difference ----
pye_use sunspots
tsset YEAR
arima S13.SUNACTIVITY, ar(1) noconstant technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(opg)
local s = _b[sigma:_cons]
local sse = _se[sigma:_cons]
pbse sec21_4_sarimax ar1 _b[ARMA:L.ar] _se[ARMA:L.ar] sigma2 `s'^2 2*`s'*`sse'
pnum sec21_4_sarimax_ll ll e(ll)
pnum sec21_4_sarimax_n n e(N)

parity_close
