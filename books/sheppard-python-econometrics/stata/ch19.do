* Sheppard, Chapter 19 (ch19.do): statistics functions on the seeded draws
* of pye_data.draws_ch19() -- moments, correlations, rank correlations and a
* simple regression.
clear all
do pye_setup.do
parity_open ch19

pye_use draws_ch19
quietly summarize x, detail
local n = r(N)
local m = r(mean)
local v = r(Var)
local sk = r(skewness)
local ku = r(kurtosis)
mata: st_local("med", strofreal(q7(st_data(., "x"), .5), "%21.0g"))
pnum sec19_3_moments n `n' mean `m' median `med' variance `v' skewness `sk' kurtosis `ku'

correlate x10 y10
local rho = r(rho)
regress y10 x10
pex sec19_3_linregress
local p = 2 * ttail(e(df_r), abs(_b[x10] / _se[x10]))
pnum sec19_3_pearson corr `rho' p `p'
pnum sec19_3_linregress_fit r2 e(r2) p `p'

spearman z2 z3
* sp.spearman reports the t-distribution p-value, r(p_tdist); Stata 18 prints r(p), from a beta fit
pnum sec19_3_spearman corr r(rho) p r(p_tdist)

ktau x10 y10
pnum sec19_3_kendall tau_a r(tau_a) tau_b r(tau_b) score r(score) se_score r(se_score) p r(p)

parity_close
