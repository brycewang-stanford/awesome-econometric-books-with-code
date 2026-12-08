* Guo and Fraser, Propensity Score Analysis, Chapter 4 (Section 4.4).
* treatreg -> etregress; mimstack/mim -> mi import flong / mi estimate.
clear all
do gf_setup.do
parity_open ch04

* 4.4.1
use "$psa/ch4/chpt4_1", clear
rename bc3_ept external3
rename bc3_ipt internal3
local x black hispanic natam chdage2 chdage3 ra
local z cgrage1 cgrage2 cgrage3 high bahigh employ open sexual provide supervis other cra47a mental arrest psh17a cidi cgneed
etregress external3 `x', treat(aodserv = `z') hazard(h1)
pall sec4_4_1_etreg_ext
quietly summarize h1
pnum sec4_4_1_hazard sd r(sd) min r(min) max r(max) h1_1 h1[1] h1_10 h1[10]
etregress internal3 `x', treat(aodserv = `z')
pall sec4_4_1_etreg_int
pttest sec4_4_1_ttest external3 aodserv _ext
pttest sec4_4_1_ttest internal3 aodserv _int
regress external3 aodserv `x' `z'
pex sec4_4_1_ols_ext
regress internal3 aodserv `x' `z'
pex sec4_4_1_ols_int
gen race=1
replace race=2 if black==1
replace race=3 if hispanic==1
replace race=4 if natam==1
gen age=3
replace age=1 if chdage2==1
replace age=2 if chdage3==1
gen cgedu=1
replace cgedu=2 if high==1
replace cgedu=3 if bahigh==1
gen mtype=1
replace mtype=2 if sexual==1
replace mtype=3 if provide==1
replace mtype=4 if supervis==1
replace mtype=5 if other==1
gen cgage=4
replace cgage=1 if cgrage1==1
replace cgage=2 if cgrage2==1
replace cgage=3 if cgrage3==1
pchi2 sec4_4_1_tab aodserv race age ra cgage cgedu employ open mtype cra47a mental arrest psh17a cidi cgneed
probit aodserv `z'
pex sec4_4_1_probit_r

* 4.4.2
use "$psa/ch4/chpt4_2", clear
gen icstsc_=icstsc9-icstsc8
gen cccpros_=cccpros9-cccpros8
local x age Femalei Black White Hisp PCEDU IncPovL PCempF Father
local z AYP05Cs pmin05 freel puptch05 age Femalei Black White Hisp PCEDU IncPovL PCempF Father icstagg icstaca icstint cccccon cccstact cccragg
etregress icstsc_ `x', treat(INTSCH = `z') vce(cluster school)
pall sec4_4_2_etreg_cl_icst
etregress cccpros_ `x', treat(INTSCH = `z') vce(cluster school)
pall sec4_4_2_etreg_cl_ccc
pttest sec4_4_2_ttest icstsc_ INTSCH _icst
pttest sec4_4_2_ttest cccpros_ INTSCH _ccc
etregress icstsc_ `x', treat(INTSCH = `z')
pall sec4_4_2_etreg_icst
etregress cccpros_ `x', treat(INTSCH = `z')
pall sec4_4_2_etreg_ccc

* 4.4.3: the 50 imputations as an flong mi data set
use "$psa/ch4/g3ragg1", clear
gen mm = 0
foreach v of varlist _all {
    if !inlist("`v'", "id", "mm") quietly replace `v' = .
}
forvalues m = 1/50 {
    append using "$psa/ch4/g3ragg`m'"
    quietly replace mm = `m' if missing(mm)
}
ds id mm, not
mi import flong, m(mm) id(id) imputed(`r(varlist)') clear
local x ageyc fmale blck whit hisp pcedu ipovl pcemft fthr
mi estimate, post cmdok: etregress raggrch `x', treat(intbl = `x' dicsaca2 dicsint2) vce(cluster schbl)
pall sec4_4_3_mi
parity_close
