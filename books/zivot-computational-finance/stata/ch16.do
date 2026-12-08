* Zivot, Chapter 16 (ch16.do): estimating the single index model.
clear all
do zcf_setup.do
parity_open ch16

zprices ba jwn msft sbux sp500, monthly from(1998m1) to(2012m5)
zret BA JWN MSFT SBUX SP500
local n = _N
local assets BA JWN MSFT SBUX
quietly summarize R_SP500
scalar m_sp = r(mean)
scalar v_sp = r(Var)
foreach s in cov cor beta alpha sig2e R2 {
    local a_`s'
}
foreach v of local assets {
    quietly correlate R_`v' R_SP500, covariance
    scalar b_`v' = r(cov_12)/v_sp
    local a_cov `a_cov' cov_`v' `=r(cov_12)'
    quietly correlate R_`v' R_SP500
    local a_cor `a_cor' cor_`v' `=r(rho)'
    quietly summarize R_`v'
    scalar a_`v' = r(mean) - b_`v'*m_sp
    scalar vv = r(Var)
    tempvar e2
    quietly gen double `e2' = (R_`v' - a_`v' - b_`v'*R_SP500)^2
    quietly summarize `e2'
    scalar s2e_`v' = r(sum)/(`n'-2)
    local a_beta `a_beta' beta_`v' b_`v'
    local a_alpha `a_alpha' alpha_`v' a_`v'
    local a_sig2e `a_sig2e' sig2e_`v' s2e_`v'
    local a_R2 `a_R2' R2_`v' `=1-s2e_`v'/vv'
}
pnum ex16_4_cov `a_cov' var_SP500 v_sp `a_cor'
pnum ex16_4_plugin `a_beta' `a_alpha' `a_sig2e' `a_R2'

drop BA JWN MSFT SBUX SP500
foreach v of local assets {
    rename R_`v' `v'
}
rename R_SP500 SP500
foreach v of local assets {
    quietly regress `v' SP500
    pex ex16_4_ols_`=lower("`v'")'
}

parity_close
