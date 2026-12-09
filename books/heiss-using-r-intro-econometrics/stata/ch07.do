* Heiss and Brunner, Using R for Introductory Econometrics, Chapter 7 --
* Stata reference run (ch07.do).
clear all
do hr_setup.do
parity_open ch07

use "$hd/wage1.dta", clear
regress wage female educ exper tenure
pex ex7_1
pex ex7_1_boolean
generate double ln_wage = log(wage)
regress ln_wage i.married##i.female educ exper c.exper#c.exper tenure c.tenure#c.tenure
pex ex7_6
regress ln_wage female educ exper c.exper#c.exper tenure c.tenure#c.tenure
pex ex7_5

use "$hd/CPS1985.dta", clear
encode gender, generate(gen)
encode occupation, generate(oc)
generate double ln_wage = log(wage)
tabulate gen
tabulate oc
* R's reference groups: male (2) and worker (6)
regress ln_wage ib2.gen ib6.oc education experience
pex sec7_1_categorical
* after relevel(): female and management
regress ln_wage i.gen i.oc education experience
pex sec7_1_newref
regress ln_wage i.gen i.oc education experience
pex sec7_2_anova_model
testparm education
local Fe = r(F)
testparm experience
local Fx = r(F)
testparm i.gen
local Fg = r(F)
testparm i.oc
pnum sec7_2_anova F_education `Fe' F_experience `Fx' F_gender `Fg' F_occupation r(F)
* the ANOVA table (partial sums of squares = type II without interactions)
anova ln_wage c.education c.experience i.gen i.oc
pnum sec7_2_anova_table ss_education e(ss_1) ss_experience e(ss_2) ss_gender e(ss_3) ss_occupation e(ss_4) F_education e(F_1) F_experience e(F_2) F_gender e(F_3) F_occupation e(F_4) ss_resid e(rss)

use "$hd/lawsch85.dta", clear
egen rc = cut(rank), at(0 11 26 41 61 101 176) icodes
tabulate rc
generate double ln_salary = log(salary)
generate double ln_libvol = log(libvol)
generate double ln_cost = log(cost)
regress ln_salary ib5.rc LSAT GPA ln_libvol ln_cost
pex ex7_8
testparm i.rc
psc ex7_8_anova_rc r(F)

use "$hd/gpa3.dta", clear
keep if spring == 1
regress cumgpa i.female##c.(sat hsperc tothrs)
pex sec7_3_interact
testparm i.female i.female#c.(sat hsperc tothrs)
psc sec7_3_ftest r(F)
psc sec7_3_fpval r(p)
regress cumgpa sat hsperc tothrs if female == 0
pex sec7_4_men
regress cumgpa sat hsperc tothrs if female == 1
pex sec7_4_women

parity_close
