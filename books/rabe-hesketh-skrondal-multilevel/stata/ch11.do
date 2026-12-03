* Chapter 11 -- Ordinal responses (schizophrenia trial)
* Reference run for ch11_ordinal_responses.py; after the book's ch11.do.
do rh_setup
parity_open ch11
use "$ml/schiz", clear
generate impso = imps
recode impso -9=. 1/2.4=1 2.5/4.4=2 4.5/5.4=3 5.5/7=4
generate weeksqrt = sqrt(week)
generate interact = weeksqrt*treatment

* 11.5 Single-level proportional-odds model
ologit impso weeksqrt treatment interact, vce(cluster id)
pex sec11_5_ologit
nlcom (_b[/cut1]) (_b[/cut2]) (_b[/cut3])
pmg sec11_5_ologit_cuts
quietly ologit impso weeksqrt treatment interact, vce(cluster id)
lincom weeksqrt + interact
plc sec11_5_lincom

* 11.6 Random-intercept proportional-odds model (7-point adaptive quadrature)
meologit impso weeksqrt treatment interact || id:
pex sec11_6_meologit
nlcom (_b[/cut1]) (_b[/cut2]) (_b[/cut3])
pmg sec11_6_meologit_cuts
quietly meologit impso weeksqrt treatment interact || id:
nlcom (_b[/var(_cons[id])])
pmg sec11_6_meologit_var
pnum sec11_6_meologit_ll ll e(ll)
estat icc
pnum sec11_6_icc icc r(icc2) se r(se2)

* 11.7 Random-coefficient model (Laplace on both sides: sp.meologit takes
* adaptive quadrature for one random effect only)
meologit impso weeksqrt treatment interact || id:, intmethod(laplace)
pnum sec11_7_ri_laplace_ll ll e(ll)
estimates store model1
* started from the random-intercept estimates: from Stata's default starting
* values the Laplace fit stalls in a non-concave region (log likelihood
* -1776.9, below the random-intercept model's -1708.1); with them it creeps through
* a non-concave region, so the difficult option is added
matrix a = e(b)
meologit impso weeksqrt treatment interact || id: weeksqrt, covariance(unstructured) intmethod(laplace) from(a) difficult
pex sec11_7_rc
pnum sec11_7_rc_ll ll e(ll)
estimates store model2
lrtest model1 model2
pnum sec11_7_lrtest chi2 r(chi2) df r(df)

parity_close
