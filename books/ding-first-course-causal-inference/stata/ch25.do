* Ding, Chapter 25 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch25
use "$dd/mr_bmisbp.dta", clear
generate double iv = beta_outcome / beta_exposure
generate double se_iv = se_outcome / beta_exposure
generate double se_iv1 = sqrt(se_outcome^2 + iv^2 * se_exposure^2) / beta_exposure
foreach s in se_iv se_iv1 {
    generate double n_`s' = iv / `s'^2
    generate double d_`s' = 1 / `s'^2
    quietly summarize n_`s'
    scalar sn_`s' = r(sum)
    quietly summarize d_`s'
    scalar sd_`s' = r(sum)
}
pnum sec25_3_fisher est scalar(sn_se_iv)/scalar(sd_se_iv) se sqrt(1/scalar(sd_se_iv)) est1 scalar(sn_se_iv1)/scalar(sd_se_iv1) se1 sqrt(1/scalar(sd_se_iv1))
generate double w = 1 / se_outcome^2
regress beta_outcome beta_exposure [aweight = w], noconstant
pex sec25_3_ivw
regress beta_outcome beta_exposure [aweight = w]
pex sec25_3_egger
parity_close
