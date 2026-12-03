* Mitchell (2021), Chapter 16 -- time as continuous (mixed, and xtreg, re for the contrasts).
clear all
do ivrm_setup.do
parity_open ch16

* 16.2
use "$iv/sleep_conlin", clear
xtset id
mixed sleep obsday || id: obsday, cov(un)
pex sec16_2_mixed
pvc sec16_2_mixed_vc
xtreg sleep obsday, re
pex sec16_2_re
plcs sec16_2_means "_cons + obsday" "_cons + 15*obsday" "_cons + 30*obsday" "_cons + 45*obsday"

* 16.3
use "$iv/sleep_conpw", clear
xtset id
mkspline day1 30 day2 = obsday
mixed sleep day1 day2 || id:
pex sec16_3_mixed
pvc sec16_3_mixed_vc
xtreg sleep day1 day2, re
pex sec16_3_re
plcs sec16_3_change "day2 - day1"

* 16.4
use "$iv/sleep_cat3conlin", clear
xtset id
mixed sleep i.group##c.obsday || id: obsday, cov(un)
pex sec16_4_mixed
pvc sec16_4_mixed_vc
testparm i.group#c.obsday
ptest sec16_4_mixed_test chi2
xtreg sleep i.group##c.obsday, re
pex sec16_4_re
plcs sec16_4_slopes "obsday" "obsday + 2.group#c.obsday" "obsday + 3.group#c.obsday"
testparm i.group#c.obsday
ptest sec16_4_test
plcs sec16_4_gaps "2.group + 2.group#c.obsday" "3.group + 3.group#c.obsday" ///
    "2.group + 45*2.group#c.obsday" "3.group + 45*3.group#c.obsday"

* 16.5
use "$iv/sleep_cat3pw", clear
xtset id
mkspline day1 30 day2 = obsday
mixed sleep i.group##(c.day1 c.day2) || id:
pex sec16_5_mixed
pvc sec16_5_mixed_vc
testparm i.group#c.day1 i.group#c.day2
ptest sec16_5_mixed_test chi2
xtreg sleep i.group##(c.day1 c.day2), re
pex sec16_5_re
plcs sec16_5_slopes "day1 + 2.group#c.day1" "day1 + 3.group#c.day1" "day2 + 2.group#c.day2" "day2 + 3.group#c.day2"
testparm i.group#c.day1 i.group#c.day2
ptest sec16_5_test

parity_close
