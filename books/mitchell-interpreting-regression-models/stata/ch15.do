* Mitchell (2021), Chapter 15 -- multilevel models (mixed, and xtreg, re for the contrasts).
clear all
do ivrm_setup.do
parity_open ch15

* 15.2
use "$iv/school_math", clear
xtset schoolid
mixed math gender clsize || schoolid:
pex sec15_2_mixed
pvc sec15_2_mixed_vc
pnum sec15_2_mixed_ll ll e(ll)
mixed math gender clsize || schoolid: gender, cov(un)
pex sec15_2_slope
pvc sec15_2_slope_vc
xtreg math gender clsize, re
pex sec15_2_re
regress math gender clsize, vce(cluster schoolid)
pex sec15_2_cluster

* 15.3
use "$iv/school_read", clear
xtset schoolid
mixed read c.ses##i.schtype || schoolid: ses, cov(un)
pex sec15_3_mixed
pvc sec15_3_mixed_vc
pnum sec15_3_mixed_ll ll e(ll)
testparm i.schtype#c.ses
ptest sec15_3_mixed_test chi2
xtreg read c.ses##i.schtype, re
pex sec15_3_re
plcs sec15_3_slopes "ses" "ses + 2.schtype#c.ses" "ses + 3.schtype#c.ses"
testparm i.schtype#c.ses
ptest sec15_3_test

* 15.4
use "$iv/school_science", clear
xtset schoolid
mixed science i.gender##i.schsize || schoolid:
pex sec15_4_mixed
pvc sec15_4_mixed_vc
testparm i.gender#i.schsize
ptest sec15_4_mixed_test chi2
xtreg science i.gender##i.schsize, re
pex sec15_4_re
plcs sec15_4_gender_gap "1.gender" "1.gender + 1.gender#2.schsize" "1.gender + 1.gender#3.schsize"
testparm i.gender#i.schsize
ptest sec15_4_test

* 15.5
use "$iv/school_write", clear
xtset schoolid
mixed write c.ses##c.stucomp || schoolid: ses, cov(un)
pex sec15_5_mixed
pvc sec15_5_mixed_vc
xtreg write c.ses##c.stucomp, re
pex sec15_5_re
plcs sec15_5_slopes "ses + 2*c.ses#c.stucomp" "ses + 6*c.ses#c.stucomp" "ses + 10*c.ses#c.stucomp" "ses + 14*c.ses#c.stucomp"

parity_close
