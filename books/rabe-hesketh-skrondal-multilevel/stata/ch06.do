* Chapter 6 -- Marginal models (wage panel, OECD growth)
* Reference run for ch06_marginal_models.py; after the book's ch6.do.
do rh_setup
parity_open ch06
use "$ml/wagepan", clear
generate educt = educ - 12
generate yeart = year - 1980
xtset nr year
local X black hisp union married exper yeart educt

* 6.3.2 Random intercept (compound symmetry)
mixed lwage `X' || nr:, mle
pex sec6_3_ri
pvc sec6_3_ri_vc
pnum sec6_3_ri_ll ll e(ll)
* 6.3.3 Random-coefficient structure
mixed lwage `X' || nr: yeart, covariance(unstructured) mle
pex sec6_3_rc
pvc sec6_3_rc_vc
pnum sec6_3_rc_ll ll e(ll)

* 6.3-6.4 Residual covariance structures
mixed lwage `X' || nr:, noconstant residuals(unstructured, t(yeart)) mle
pex sec6_3_un
pnum sec6_3_un_ll ll e(ll)
mixed lwage `X' || nr:, noconstant residuals(exchangeable) mle
pex sec6_3_exch
pnum sec6_3_exch_ll ll e(ll)
mixed lwage `X' || nr:, noconstant residuals(ar 1, t(yeart)) mle
pex sec6_3_ar1
pnum sec6_3_ar1_ll ll e(ll)
mixed lwage `X' || nr:, residuals(ar 1, t(yeart)) mle
pex sec6_4_ri_ar1
pnum sec6_4_ri_ar1_ll ll e(ll)
mixed lwage `X' || nr: yeart, covariance(unstructured) residuals(independent, by(yeart)) mle
pex sec6_4_rc_het
pnum sec6_4_rc_het_ll ll e(ll)
generate ethnic = black*1 + hisp*2
mixed lwage `X' || nr:, residuals(independent, by(ethnic)) mle
pex sec6_4_ri_het
pnum sec6_4_ri_het_ll ll e(ll)
mixed lwage `X' || nr:, noconstant residuals(ar 1, t(yeart) by(ethnic)) mle
pex sec6_4_ar1_by
pnum sec6_4_ar1_by_ll ll e(ll)

* 6.6 GEE with AR(1) working correlation
xtgee lwage `X', corr(ar 1) vce(robust) tolerance(1e-12) iterate(1000)
pex sec6_6_gee_ar1
xtgee lwage `X', corr(exchangeable) vce(robust) tolerance(1e-12) iterate(1000)
pex sec6_6_gee_exch

* 6.7.3 Panel-corrected standard errors
use "$ml/garrett", clear
xtset country year
generate left_organ = leftpow*organ
xtpcse gdp oildep demand leftpow organ left_organ
pex sec6_7_pcse
xtpcse gdp oildep demand leftpow organ left_organ, correlation(ar1)
pex sec6_7_pcse_ar1
pnum sec6_7_rho ar1_rho e(rho)

parity_close
