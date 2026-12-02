* 陈强《计量经济学及Stata应用》(2nd ed.), Chapter 10 -- instrumental variables:
* 2SLS and LIML for the return to schooling with IQ instrumented by med and
* kww, over-identification, first-stage and endogeneity tests (Chapter_10.do,
* section 10.9). After each ivregress, endoglast reposts e(b) in StatsPAI's
* order (exogenous, instrumented, constant) for pex.
clear all
do cq_setup.do
parity_open ch10

use "$cq/grilic.dta", clear
reg lnw s expr tenure rns smsa, r
pex sec10_9_ols_no_iq
reg lnw s iq expr tenure rns smsa, r
pex sec10_9_ols_with_iq
* the first stage that the first option displays (same robust VCE)
reg iq s expr tenure rns smsa med kww, r
pex sec10_9_first
test med kww
pnum sec10_9_first_test F r(F) df r(df) df_r r(df_r)
ivregress 2sls lnw s expr tenure rns smsa (iq=med kww), r first
estat overid
pnum sec10_9_overid score r(score) df r(df)
endoglast
pex sec10_9_tsls

quietly ivregress 2sls lnw s expr tenure rns smsa (iq=med kww)
estat firststage
matrix F = r(singleresults)
pnum sec10_9_firststage r2 F[1,1] r2_a F[1,2] partial_r2 F[1,3] F F[1,4] mineig r(mineig)
endoglast
pex sec10_9_iv
ivregress liml lnw s expr tenure rns smsa (iq=med kww), r
endoglast
pex sec10_9_liml

qui reg lnw iq s expr tenure rns smsa
estimates store ols
qui ivregress 2sls lnw s expr tenure rns smsa (iq=med kww)
estimates store iv
hausman iv ols, constant sigmamore
pnum sec10_9_hausman chi2 r(chi2) df r(df)
estat endogenous
pnum sec10_9_endog durbin r(durbin) wu r(wu)

parity_close
