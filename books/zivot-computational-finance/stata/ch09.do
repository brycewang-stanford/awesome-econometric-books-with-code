* Zivot, Chapter 9 (ch09.do): hypothesis tests in the GWN model.
clear all
do zcf_setup.do
parity_open ch09

* 9.3 simulated sample (NumPy draws, see zcf_data.sim_returns)
import delimited using "$csv/sim60.csv", varnames(1) asdouble clear
quietly summarize ret
scalar m60 = r(mean)
scalar se_known = 0.10/sqrt(r(N))
local az se se_known muhat m60
local a1
local at
foreach l in 05 06 10 {
    scalar z`l' = (m60 - 0.`l')/se_known
    local az `az' z`l' z`l' p`l' 2*(1-normal(abs(z`l')))
    local a1 `a1' z`l' z`l' p`l' 1-normal(z`l')
    quietly ttest ret == 0.`l'
    local at `at' t`l' `=r(t)' p`l' `=r(p)'
}
pnum ex9_3_z `az'
pnum ex9_3_z1 `a1'
pnum ex9_3_t `at' sehat `=r(se)' qt975 invt(59,0.975)

* 9.4 MSFT, SBUX, S&P 500 monthly cc returns
zprices msft sbux sp500, monthly from(1998m1) to(2012m5)
zret MSFT SBUX SP500
local n = _N
local am
foreach s in mu se z p lo hi {
    local a_`s'
}
foreach v in MSFT SBUX SP500 {
    quietly summarize r_`v'
    scalar mu_`v' = r(mean)
    scalar sd_`v' = r(sd)
    scalar v_`v' = r(Var)
    scalar se_`v' = r(sd)/sqrt(`n')
    scalar z_`v' = mu_`v'/se_`v'
    local a_mu `a_mu' mu_`v' mu_`v'
    local a_se `a_se' se_`v' se_`v'
    local a_z `a_z' z_`v' z_`v'
    local a_p `a_p' p_`v' 2*(1-normal(abs(z_`v')))
    local a_lo `a_lo' lo_`v' mu_`v'-2*se_`v'
    local a_hi `a_hi' hi_`v' mu_`v'+2*se_`v'
}
pnum ex9_4_means `a_mu' `a_se' `a_z' `a_p' `a_lo' `a_hi'
local ac
foreach p in MSFT_SBUX MSFT_SP500 SBUX_SP500 {
    gettoken a b : p, parse("_")
    local b = substr("`b'", 2, .)
    quietly correlate r_`a' r_`b'
    scalar c_`p' = r(rho)
    scalar sc_`p' = (1-c_`p'^2)/sqrt(`n')
    scalar zc_`p' = (c_`p'-0.5)/sc_`p'
    local ac `ac' cor_`p' c_`p' se_`p' sc_`p' z_`p' zc_`p' p_`p' 2*(1-normal(abs(zc_`p'))) lo_`p' c_`p'-2*sc_`p' hi_`p' c_`p'+2*sc_`p'
}
pnum ex9_4_cor `ac'
quietly correlate r_MSFT r_SBUX, covariance
scalar dmu = mu_MSFT - mu_SBUX
scalar sed = sqrt((v_MSFT + v_SBUX - 2*r(cov_12))/`n')
pnum ex9_4_diff delta dmu se sed S abs(dmu/sed)
scalar rf = 0.03/12
scalar sr1 = (mu_MSFT-rf)/sd_MSFT
scalar sr2 = (mu_SBUX-rf)/sd_SBUX
scalar sesr = sqrt(2+0.5*(sr1^2+sr2^2)-2*c_MSFT_SBUX*(1+0.5*sr1*sr2))
pnum ex9_4_sharpe sr_MSFT sr1 sr_SBUX sr2 delta sr1-sr2 se sesr S abs((sr1-sr2)/sesr)

* 9.6 Jarque-Bera from the moments
local a q1 invchi2(2,0.90) q2 invchi2(2,0.95) q3 invchi2(2,0.99)
foreach s in skew ekurt jb p {
    local b_`s'
}
foreach v in MSFT SBUX SP500 {
    quietly summarize r_`v', detail
    scalar sk_`v' = r(skewness)
    scalar ek_`v' = r(kurtosis) - 3
    scalar jb_`v' = `n'*(sk_`v'^2/6 + ek_`v'^2/24)
    local b_skew `b_skew' skew_`v' sk_`v'
    local b_ekurt `b_ekurt' ekurt_`v' ek_`v'
    local b_jb `b_jb' jb_`v' jb_`v'
    local b_p `b_p' p_`v' chi2tail(2,jb_`v')
}
pnum ex9_6_jb `a' `b_skew' `b_ekurt' `b_jb' `b_p'

* rolling 24-month mean and sd of SBUX with ±2 SE bands: ranges over the windows
mata:
x = st_data(., "r_SBUX"); w = 24; k = rows(x) - w + 1
M = J(k, 1, .); S = J(k, 1, .)
for (i = 1; i <= k; i++) {
    z = x[|i \ i + w - 1|]
    M[i] = mean(z); S[i] = sqrt(variance(z))
}
f = "%21.0g"
a = "mumin " + strofreal(min(M), f) + " mumax " + strofreal(max(M), f) + " sdmin " + strofreal(min(S), f)
a = a + " sdmax " + strofreal(max(S), f) + " lomu_min " + strofreal(min(M - 2*S/sqrt(24)), f)
a = a + " himu_max " + strofreal(max(M + 2*S/sqrt(24)), f) + " losd_min " + strofreal(min(S - 2*S/sqrt(48)), f)
a = a + " hisd_max " + strofreal(max(S + 2*S/sqrt(48)), f) + " nwin " + strofreal(k)
st_local("args", a)
end
pnum ex9_6_roll `args'

* 9.11 five stocks, monthly cc returns 1998-02 to 2014-12
zprices amzn ba cost jwn sbux, monthly
zret AMZN BA COST JWN SBUX
local n = _N
local stocks AMZN BA COST JWN SBUX
local ae
local ase
foreach s in mu s2 sd {
    local e_`s'
    local s_`s'
}
foreach v of local stocks {
    quietly summarize r_`v'
    local e_mu `e_mu' mu_`v' `=r(mean)'
    local e_s2 `e_s2' s2_`v' `=r(Var)'
    local e_sd `e_sd' sd_`v' `=r(sd)'
    local s_mu `s_mu' mu_`v' `=r(sd)/sqrt(`n')'
    local s_s2 `s_s2' s2_`v' `=r(Var)/sqrt(`n'/2)'
    local s_sd `s_sd' sd_`v' `=r(sd)/sqrt(2*`n')'
}
pnum ex9_11_est `e_mu' `e_s2' `e_sd'
local acor
local acov
local asec
local lower
local rest `stocks'
foreach a of local stocks {
    gettoken first rest : rest
    foreach b of local rest {
        quietly correlate r_`a' r_`b'
        local acor `acor' cor_`a'_`b' `=r(rho)'
        local asec `asec' cor_`a'_`b' `=(1-r(rho)^2)/sqrt(`n')'
        quietly correlate r_`a' r_`b', covariance
        local acov `acov' cov_`a'_`b' `=r(cov_12)'
        local lower `lower' `a'_`b'
    }
}
pnum ex9_11_corr `acor' `acov'
pnum ex9_11_se `s_mu' `s_s2' `s_sd' `asec'

* bootstrap on the resamples sp.bootstrap draws (boot_five203.csv, 1-based row numbers)
mata:
I = strtoreal(tokens(subinstr(invtokens(cat("$csv/boot_five203.csv")'), ",", " ")))
I = colshape(I, 203)
X = st_data(., ("r_AMZN", "r_BA", "r_COST", "r_JWN", "r_SBUX"))
real rowvector gwn(real matrix Z) {
    real matrix V, R
    real rowvector c
    real scalar i, j
    V = variance(Z)
    R = V :/ sqrt(diagonal(V) * diagonal(V)')
    c = J(1, 0, .)
    for (i = 1; i <= 5; i++) {
        for (j = i + 1; j <= 5; j++) c = c, R[i, j]
    }
    return((mean(Z), diagonal(V)', sqrt(diagonal(V))', c))
}
T = J(rows(I), 25, .)
for (b = 1; b <= rows(I); b++) T[b, .] = gwn(X[I[b, .]', .])
se = sqrt(diagonal(variance(T)))'
nm = tokens("AMZN BA COST JWN SBUX")
lo = tokens(st_local("lower"))
f = "%21.0g"
a = ""
for (k = 1; k <= 5; k++) a = a + " mu_" + nm[k] + " " + strofreal(se[k], f)
for (k = 1; k <= 5; k++) a = a + " s2_" + nm[k] + " " + strofreal(se[5 + k], f)
for (k = 1; k <= 5; k++) a = a + " sd_" + nm[k] + " " + strofreal(se[10 + k], f)
for (k = 1; k <= 10; k++) a = a + " cor_" + lo[k] + " " + strofreal(se[15 + k], f)
st_local("aboot", a)
z = invnormal(0.05)
a = ""
for (k = 1; k <= 5; k++) {
    x = X[., k]
    e = (exp(mean(x) + sqrt(variance(x))*z) - 1)*100000
    t = J(999, 1, .)
    for (b = 1; b <= 999; b++) {
        y = x[I[b, .]']
        t[b] = (exp(mean(y) + sqrt(variance(y))*z) - 1)*100000
    }
    a = a + " est_" + nm[k] + " " + strofreal(e, f) + " bias_" + nm[k] + " " + strofreal(mean(t) - e, f)
    a = a + " se_" + nm[k] + " " + strofreal(sqrt(variance(t)), f)
}
st_local("avar", a)
end
pnum ex9_11_boot `aboot'
pnum ex9_11_varboot `avar'

parity_close
