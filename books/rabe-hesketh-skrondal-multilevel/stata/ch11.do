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
* The same model with the mode-curvature rule that sp.meologit's nAGQ uses
meologit impso weeksqrt treatment interact || id:, intmethod(mcaghermite)
pex sec11_6_meologit_mcag
nlcom (_b[/cut1]) (_b[/cut2]) (_b[/cut3])
pmg sec11_6_meologit_mcag_cuts
quietly meologit impso weeksqrt treatment interact || id:, intmethod(mcaghermite)
nlcom (_b[/var(_cons[id])])
pmg sec11_6_meologit_mcag_var
pnum sec11_6_meologit_mcag_ll ll e(ll)

* 11.7 Random-coefficient model (Laplace on both sides; the adaptive
* quadrature fit with a random slope is not compared yet)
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

* 11.10 Random-intercept ordinal probit with grader bias (the book's meoprobit line)
use "$ml/essays", clear
meoprobit grade i.grader || essay:, intpoints(8)
pex sec11_10_meoprobit
pnum sec11_10_meoprobit_ll ll e(ll)
nlcom (_b[/cut1]) (_b[/cut2]) (_b[/cut3]) (_b[/cut4]) (_b[/cut5]) (_b[/cut6]) (_b[/cut7])
pmg sec11_10_meoprobit_cuts
quietly meoprobit grade i.grader || essay:, intpoints(8)
nlcom (_b[/var(_cons[essay])])
pmg sec11_10_meoprobit_var

parity_close
