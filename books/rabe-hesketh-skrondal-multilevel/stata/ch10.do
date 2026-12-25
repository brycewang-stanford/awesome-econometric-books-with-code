* Chapter 10 -- Dichotomous or binary responses (women's labour force, toenail infection)
* Reference run for ch10_binary_responses.py; after the book's ch10.do.
do rh_setup
parity_open ch10
use "$ml/womenlf", clear
recode workstat 2=1

* 10.2 Single-level models
logit workstat husbinc i.chilpres
pex sec10_2_logit
pnum sec10_2_logit_ll ll e(ll)
glm workstat husbinc i.chilpres, link(logit) family(binomial)
pex sec10_2_glm
probit workstat husbinc i.chilpres
pex sec10_2_probit

* 10.5 Population-averaged logit with cluster-robust standard errors
use "$ml/toenail", clear
xtset patient visit
generate trt_month = treatment*month
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
logit outcome treatment month trt_month, vce(cluster patient) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec10_5_logit_cluster

* 10.6 Random-intercept logistic regression
xtlogit outcome treatment month trt_month, intpoints(30)
pex sec10_6_xtlogit
pnum sec10_6_xtlogit_ll ll e(ll)
melogit outcome treatment month trt_month || patient:, intpoints(30)
pex sec10_6_melogit
lincom treatment + trt_month*20
plc sec10_9_lincom
nlcom (_b[/var(_cons[patient])])
pmg sec10_6_melogit_var
pnum sec10_6_melogit_ll ll e(ll)
* 10.8.1 Intraclass correlation of the latent responses
estat icc
pnum sec10_8_icc icc r(icc2) se r(se2)
* The same model with the mode-curvature rule that sp.melogit's nAGQ uses
melogit outcome treatment month trt_month || patient:, intpoints(30) intmethod(mcaghermite)
pex sec10_6_melogit_mcag
nlcom (_b[/var(_cons[patient])])
pmg sec10_6_melogit_mcag_var
pnum sec10_6_melogit_mcag_ll ll e(ll)
* 10.10.2 Laplace approximation
* (tighter than the default stopping rule, which leaves the estimates 5e-5 short)
melogit outcome treatment month trt_month || patient:, intmethod(laplace) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec10_10_laplace
nlcom (_b[/var(_cons[patient])])
pmg sec10_10_laplace_var
pnum sec10_10_laplace_ll ll e(ll)

* 10.13.1 Conditional logistic regression
clogit outcome month trt_month, group(patient)
pex sec10_13_clogit
* 10.13.2 GEE
xtgee outcome treatment month trt_month, link(logit) family(binomial) corr(exchangeable) vce(robust) tolerance(1e-12) iterate(1000)
pex sec10_13_gee

parity_close
