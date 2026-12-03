* Baum, IMEUS 2e, Chapter 5 -- specifying the functional form (author's ch5.do).
* Numbered ex5_1, ex5_2, ... in the order of the do-file. Graphs (graph matrix,
* avplots, rvpplot) and the lists of the five largest values are left out; the
* lists' variables are exported as summaries.
clear all
do bm_setup.do
parity_open ch05

use "$wu/nlsw88", clear
regress wage ttl_exp tenure c.grade##c.grade
pex ex5_1

quietly regress wage ttl_exp tenure c.grade i.(race south smsa union)
pex ex5_2
estat ovtest
pnum ex5_2_ovtest stat r(F) df r(df) df_r r(df_r) p r(p)
estat ovtest, rhs
pnum ex5_2_ovrhs stat r(F) df r(df) df_r r(df_r) p r(p)

regress wage c.ttl_exp##c.grade tenure i.(race south smsa union)
pex ex5_3
margins, dydx(*)
pmg ex5_4

quietly regress wage c.ttl_exp##c.grade tenure i.(race south smsa union)
predict double lev if e(sample), leverage
predict double eps if e(sample), residual
generate double eps2 = eps^2
psumm ex5_5 wage if e(sample)
psumm ex5_5_lev lev eps2
predict double dfits if e(sample), dfits
quietly generate cutoff = abs(dfits) > 2*sqrt((e(df_m)+1)/e(N)) & e(sample)
replace cutoff = . if !e(sample)
psumm ex5_6 dfits cutoff

quietly regress wage c.ttl_exp##c.grade tenure i.(race south smsa union)
dfbeta ttl_exp
quietly generate dfcut = abs(_dfbeta_1) > 2/sqrt(e(N)) & e(sample)
replace dfcut = . if !e(sample)
psumm ex5_7 _dfbeta_1 dfcut

use "$wu/nlsw88", clear
generate lwage = log(wage)
regress lwage ttl_exp tenure c.grade i.(race south smsa union), robust
pex ex5_8
levpredict w_norm, print
levpredict w_duan, duan print
psumm ex5_9 wage w_norm w_duan if e(sample)

poisson wage ttl_exp tenure c.grade i.(race south smsa union), robust nolog
pex ex5_10
predict w_poisson if e(sample), n
psumm ex5_11 wage w_poisson if e(sample)

glm wage ttl_exp tenure c.grade i.(race south smsa union), family(gamma) link(log)
pex ex5_12
predict w_glm if e(sample), mu
psumm ex5_13 wage w_glm if e(sample)

parity_close
