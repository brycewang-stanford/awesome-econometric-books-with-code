* Brooks, Chapter 22 -- limited dependent variable models (ch22.do)
clear all
do bf_setup.do
parity_open ch22
use "$bf/MSc_fail.dta", clear
local X age english female work_experience agrade belowbgrade pg_degree year2004 year2005 year2006 year2007
regress fail `X'
pex sec22_1_lpm
logit fail `X', vce(robust)
estimates store lg
pex sec22_2_logit
probit fail `X', vce(robust)
pex sec22_3_probit
margins, dydx(*) post
pex sec22_4_probit_ame
estimates restore lg
margins, dydx(*) post
pex sec22_5_logit_ame
parity_close
