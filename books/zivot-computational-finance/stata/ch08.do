* Zivot, Chapter 8 (ch08.do): delta method, jackknife and bootstrap for MSFT returns.
clear all
do zcf_setup.do
parity_open ch08

zprices msft, monthly from(1998m1) to(2012m5)
zret MSFT
local n = _N
scalar W0 = 100000
scalar rf = 0.03/12
scalar z05 = invnormal(0.05)
scalar z01 = invnormal(0.01)
scalar z001 = invnormal(0.001)
quietly summarize R_MSFT
scalar muS = r(mean)
scalar sdS = r(sd)
quietly summarize r_MSFT
scalar muC = r(mean)
scalar sdC = r(sd)
pnum ex8_1_est mu_cc muC sigma_cc sdC mu_simple muS sigma_simple sdS se_mu_cc sdC/sqrt(`n') ///
    se_sigma_cc sdC/sqrt(2*`n') se_mu_simple sdS/sqrt(`n') se_sigma_simple sdS/sqrt(2*`n')
pnum ex8_2_f f1 muS+sdS*z05 f2 -W0*(muS+sdS*z05) f3 -W0*(exp(muC+sdC*z05)-1) f4 (muS-rf)/sdS

* 8.3 analytic standard errors
local args
foreach l in 05 01 001 {
    scalar q`l' = muS + sdS*z`l'
    scalar se_q`l' = sdS/sqrt(`n')*sqrt(1+0.5*z`l'^2)
    local args `args' q`l' q`l' se_q`l' se_q`l' lo_q`l' q`l'-2*se_q`l' hi_q`l' q`l'+2*se_q`l'
}
pnum ex8_3_q `args'
local args
foreach l in 05 01 {
    local args `args' varN`l' -q`l'*W0 se_varN`l' W0*se_q`l'
    scalar qc`l' = muC + sdC*z`l'
    scalar seqc`l' = sdC/sqrt(`n')*sqrt(1+0.5*z`l'^2)
    scalar vLN`l' = -W0*(exp(qc`l')-1)
    scalar svLN`l' = W0*exp(qc`l')*seqc`l'
    local args `args' varLN`l' vLN`l' se_varLN`l' svLN`l' lo_varLN`l' vLN`l'-2*svLN`l' hi_varLN`l' vLN`l'+2*svLN`l'
}
pnum ex8_3_var `args'
scalar SR = muS - rf
scalar seSR = sqrt((1/`n')*(1+0.5*SR^2))
pnum ex8_3_sr sr SR se_sr seSR lo SR-2*seSR hi SR+2*seSR sr_ratio (muS-rf)/sdS

* delta method: post (mu, sigma) with a diagonal covariance, then nlcom
capture program drop dmpost
program define dmpost
    args mu sd n
    matrix b = (`mu', `sd')
    matrix colnames b = mu sigma
    matrix V = (`sd'^2/`n', 0 \ 0, `sd'^2/(2*`n'))
    matrix colnames V = mu sigma
    matrix rownames V = mu sigma
    ereturn post b V
end
local i = 0
foreach e in "_b[mu]+_b[sigma]*invnormal(.05)" "-100000*(_b[mu]+_b[sigma]*invnormal(.05))" ///
    "-100000*(exp(_b[mu]+_b[sigma]*invnormal(.05))-1)" "(_b[mu]-0.03/12)/_b[sigma]" {
    local ++i
    if `i' == 3 dmpost `=muC' `=sdC' `n'
    else dmpost `=muS' `=sdS' `n'
    quietly nlcom (f: `e'), post
    pnum ex8_3_dm`i' est _b[f] se _se[f]
    scalar sedm`i' = _se[f]
}

* 8.5 jackknife
quietly jackknife mu=r(mean), rclass: summarize R_MSFT
pnum ex8_5_jack_mu est _b[mu] se _se[mu] se_analytic sdS/sqrt(`n')
local i = 0
foreach e in "r(mean)+r(sd)*invnormal(.05)" "-100000*(r(mean)+r(sd)*invnormal(.05))" ///
    "-100000*(exp(r(mean)+r(sd)*invnormal(.05))-1)" "(r(mean)-0.03/12)/r(sd)" {
    local ++i
    local v = cond(`i' == 3, "r_MSFT", "R_MSFT")
    quietly jackknife f=(`e'), rclass: summarize `v'
    pnum ex8_5_jack_f`i' est _b[f] se _se[f] se_dm sedm`i'
}
quietly jackknife mu=r(mean) sigma=r(sd), rclass: summarize R_MSFT
matrix V = e(V)
pnum ex8_5_jack_vec v_mu V[1,1] v_sigma V[2,2] c_mu_sigma V[1,2] corr V[1,2]/sqrt(V[1,1]*V[2,2])

* 8.6 bootstrap on the resamples sp.bootstrap draws (boot_msft172.csv, 1-based row numbers)
mata:
I = strtoreal(tokens(subinstr(invtokens(cat("$csv/boot_msft172.csv")'), ",", " ")))
I = colshape(I, 172)
xS = st_data(., "R_MSFT"); xC = st_data(., "r_MSFT")
W0 = 100000; rf = 0.03/12; z = invnormal(0.05)
real rowvector fstats(real colvector x, real scalar W0, real scalar rf, real scalar z) {
    real scalar m, s
    m = mean(x); s = sqrt(variance(x))
    return((m, s, m + s*z, -W0*(m + s*z), -W0*(exp(m + s*z) - 1), (m - rf)/s))
}
T = J(rows(I), 6, .)
for (b = 1; b <= rows(I); b++) {
    T[b, .] = fstats(xS[I[b, .]'], W0, rf, z)
    T[b, 5] = fstats(xC[I[b, .]'], W0, rf, z)[5]
}
E = fstats(xS, W0, rf, z); E[5] = fstats(xC, W0, rf, z)[5]
f = "%21.0g"
st_local("brute", "est " + strofreal(E[1], f) + " bias " + strofreal(mean(T[., 1]) - E[1], f) + " se " + strofreal(sqrt(variance(T[., 1])), f))
T = T[1..999, .]
nm = ("mu", "sigma", "f1", "f2", "f3", "f4")
for (k = 1; k <= 6; k++) {
    st_local("b_" + nm[k], "est " + strofreal(E[k], f) + " bias " + strofreal(mean(T[., k]) - E[k], f) + " se " + strofreal(sqrt(variance(T[., k])), f))
}
end
pnum ex8_6_boot_brute `brute'
foreach k in mu sigma f1 f2 f3 f4 {
    pnum ex8_6_boot_`k' `b_`k''
}

parity_close
