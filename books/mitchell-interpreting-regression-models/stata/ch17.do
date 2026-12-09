* Mitchell (2021), Chapter 17 -- time as categorical (mixed with a random intercept or
* residual covariance structures, and xtreg, re for the contrasts).
clear all
do ivrm_setup.do
parity_open ch17

* 17.2
use "$iv/sleep_cat3", clear
xtset id
mixed sleep i.month || id:
pex sec17_2_mixed
pvc sec17_2_mixed_vc
testparm i.month
ptest sec17_2_mixed_test chi2
xtreg sleep i.month, re
pex sec17_2_re
margins month
pmg sec17_2_means
contrast ar.month, nowald
pmg sec17_2_ar
testparm i.month
ptest sec17_2_test
mixed sleep i.month || id:, noconstant residuals(unstructured, t(month))
pex sec17_2_un
pnum sec17_2_un_ll ll e(ll)
mixed sleep i.month || id:, noconstant residuals(ar 1, t(month))
pex sec17_2_ar1
pnum sec17_2_ar1_ll ll e(ll)

* 17.3
use "$iv/sleep_catcat23", clear
xtset id
mixed sleep i.group##i.month || id:
pex sec17_3_mixed
pvc sec17_3_mixed_vc
testparm i.group#i.month
ptest sec17_3_mixed_test chi2
xtreg sleep i.group##i.month, re
pex sec17_3_re
plcs sec17_3_simple "2.group" "2.group + 2.group#2.month" "2.group + 2.group#3.month"
testparm i.group#i.month
ptest sec17_3_test

* 17.4
use "$iv/sleep_catcat33", clear
xtset id
mixed sleep i.group##i.month || id:
pex sec17_4_mixed
pvc sec17_4_mixed_vc
testparm i.group#i.month
ptest sec17_4_mixed_test chi2
xtreg sleep i.group##i.month, re
pex sec17_4_re
contrast r.group#r.month, nowald
pmg sec17_4_inter
testparm i.group#i.month
ptest sec17_4_test
plcs sec17_4_simple_m3 "2.group + 2.group#3.month" "3.group + 3.group#3.month"

parity_close
