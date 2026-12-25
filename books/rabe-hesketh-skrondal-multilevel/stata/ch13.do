* Chapter 13 -- Counts (doctor visits)
* Reference run for ch13_counts.py; after the book's ch13.do.
do rh_setup
parity_open ch13
use "$ml/drvisits", clear
xtset id
local X reform age educ married badh loginc summer

* 13.4 Poisson with cluster-robust standard errors
poisson numvisit `X', vce(cluster id)
pex sec13_4_poisson_cluster
* 13.5 Random-intercept Poisson (12-point adaptive quadrature)
xtpoisson numvisit `X', normal
pex sec13_5_xtpoisson
pnum sec13_5_xtpoisson_ll ll e(ll)
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
mepoisson numvisit `X' || id:, intpoints(12) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec13_5_mepoisson
nlcom (_b[/var(_cons[id])])
pmg sec13_5_mepoisson_var
* 13.6 Random coefficient of reform (Laplace on both sides; the adaptive
* quadrature fit with a random slope is not compared yet)
mepoisson numvisit `X' || id:, intmethod(laplace)
pnum sec13_6_ri_laplace_ll ll e(ll)
estimates store meri
mepoisson numvisit `X' || id: reform, covariance(unstructured) intmethod(laplace)
pex sec13_6_rc
pnum sec13_6_rc_ll ll e(ll)
estimates store merc
lrtest meri merc
pnum sec13_6_lrtest chi2 r(chi2)

* 13.7 Overdispersion
nbreg numvisit `X', dispersion(mean)
pex sec13_7_nb2
pnum sec13_7_nb2_alpha nb_alpha e(alpha)
nbreg numvisit `X', dispersion(constant)
pex sec13_7_nb1
glm numvisit `X', irls family(poisson) link(log) scale(x2)
pex sec13_7_glm_x2
menbreg numvisit `X' || id:, dispersion(mean)
pex sec13_7_menbreg
pnum sec13_7_menbreg_ll ll e(ll)

* 13.8 Fixed effects
xtpoisson numvisit reform educ married badh loginc summer, fe
pex sec13_8_xtpoisson_fe
* 13.9 GEE
xtgee numvisit `X', family(poisson) link(log) vce(robust) tolerance(1e-12) iterate(1000)
pex sec13_9_gee

parity_close
