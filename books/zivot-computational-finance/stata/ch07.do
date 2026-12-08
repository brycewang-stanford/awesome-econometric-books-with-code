* Zivot, Chapter 7 (ch07.do): estimating the GWN model.
clear all
do zcf_setup.do
parity_open ch07

zprices msft sbux sp500, monthly from(1998m1) to(2012m5)
zret MSFT SBUX SP500
local n = _N
local names MSFT SBUX SP500

local amu
local as
foreach v of local names {
    quietly summarize r_`v'
    scalar mu_`v' = r(mean)
    scalar s2_`v' = r(Var)
    scalar sd_`v' = r(sd)
    local amu `amu' mu_`v' mu_`v'
    local as `as' s2_`v' s2_`v'
}
foreach v of local names {
    local as `as' sd_`v' sd_`v'
}
pnum ex7_4_mu `amu'
pnum ex7_4_sigma `as'

local acov
local acor
foreach p in MSFT_SBUX MSFT_SP500 SBUX_SP500 {
    gettoken a b : p, parse("_")
    local b = substr("`b'", 2, .)
    quietly correlate r_`a' r_`b', covariance
    scalar cov_`p' = r(cov_12)
    quietly correlate r_`a' r_`b'
    scalar cor_`p' = r(rho)
    scalar secov_`p' = sqrt(s2_`a'*s2_`b'*(1+cor_`p'^2))/sqrt(`n')
    scalar secor_`p' = (1-cor_`p'^2)/sqrt(`n')
    local acov `acov' cov_`p' cov_`p'
    local acor `acor' cor_`p' cor_`p'
}
pnum ex7_4_cov `acov'
pnum ex7_4_cor `acor'

local a1
local a2
local a3
local a4
foreach v of local names {
    scalar semu_`v' = sd_`v'/sqrt(`n')
    scalar ses2_`v' = s2_`v'/sqrt(`n'/2)
    scalar sesd_`v' = sd_`v'/sqrt(2*`n')
    local a1 `a1' mu_`v' semu_`v'
    local a2 `a2' s2_`v' ses2_`v'
    local a3 `a3' sd_`v' sesd_`v'
    local a4 `a4' tstat_`v' mu_`v'/semu_`v'
}
local a5
local a6
foreach p in MSFT_SBUX MSFT_SP500 SBUX_SP500 {
    local a5 `a5' cov_`p' secov_`p'
    local a6 `a6' cor_`p' secor_`p'
}
pnum ex7_5_se `a1' `a2' `a3' `a5' `a6' `a4'

local aci
foreach v of local names {
    quietly ci means r_`v'
    local aci `aci' lo_`v' `=r(lb)' hi_`v' `=r(ub)'
}
pnum ex7_5_ci_mu `aci'

local ap
foreach v of local names {
    local ap `ap' s2lo_`v' s2_`v'-2*ses2_`v' s2hi_`v' s2_`v'+2*ses2_`v'
}
foreach v of local names {
    local ap `ap' sdlo_`v' sd_`v'-2*sesd_`v' sdhi_`v' sd_`v'+2*sesd_`v'
}
foreach p in MSFT_SBUX MSFT_SP500 SBUX_SP500 {
    local ap `ap' covlo_`p' cov_`p'-2*secov_`p' covhi_`p' cov_`p'+2*secov_`p'
}
foreach p in MSFT_SBUX MSFT_SP500 SBUX_SP500 {
    local ap `ap' corlo_`p' cor_`p'-2*secor_`p' corhi_`p' cor_`p'+2*secor_`p'
}
pnum ex7_5_ci_other `ap'

* five stocks, monthly log returns 1998-02 to 2014-12
zprices amzn ba cost jwn sbux, monthly
zret AMZN BA COST JWN SBUX
local n = _N
local args n `n'
foreach v in AMZN BA COST JWN SBUX {
    local args `args' first_`v' r_`v'[1]
}
foreach v in AMZN BA COST JWN SBUX {
    local args `args' last_`v' r_`v'[_N]
}
pnum ex7_9_five `args'

parity_close
