* Wooldridge, Introductory Econometrics (7e), Chapter 13 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch13.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch13

* Example 13.1
bcuse fertil1, clear nodesc
regress kids educ age agesq black east northcen west farm othrural town smcity y74 y76 y78 y80 y82 y84
pex ex13_1
test y74 y76 y78 y80 y82 y84
psc ex13_1_ftest r(F)

* Example 13.2
bcuse cps78_85, clear nodesc
regress lwage y85 educ y85educ exper expersq union female y85fem
pex ex13_2

* Example 13.3
bcuse kielmc, clear nodesc
regress rprice nearinc if year == 1981
pex ex13_3_1981
regress rprice nearinc if year == 1978
pex ex13_3_1978
regress rprice y81 nearinc y81nrinc
pex ex13_3_did
regress rprice y81 nearinc y81nrinc age agesq
pex ex13_3_age
regress rprice y81 nearinc y81nrinc age agesq intst land area rooms baths
pex ex13_3_full
regress lrprice y81 nearinc y81nrinc
pex ex13_3_log

* Example 13.4
bcuse injury, clear nodesc
regress ldurat afchnge highearn afhigh if ky == 1
pex ex13_4
regress ldurat afchnge highearn afhigh male married head neck upextr trunk lowback lowextr occdis manuf construc if ky == 1
pex ex13_4_controls

* Example 13.5
bcuse slp75_81, clear nodesc
regress cslpnap ctotwrk ceduc cmarr cyngkid cgdhlth
pex ex13_5
test ceduc cmarr cyngkid cgdhlth
psc ex13_5_ftest r(F)

* Example 13.6
bcuse crime2, clear nodesc
regress crmrte unem if d87 == 1
pex ex13_6_1987
regress crmrte d87 unem
pex ex13_6_pooled
regress ccrmrte cunem
pex ex13_6_fd
regress ccrmrte cunem, vce(robust)
pex ex13_6_fd_robust

* Example 13.7
bcuse traffic1, clear nodesc
regress cdthrte copen cadmn
pex ex13_7

* Example 13.8
bcuse ezunem, clear nodesc
regress guclms d82 d83 d84 d85 d86 d87 d88 cez
pex ex13_8

* Example 13.9
bcuse crime4, clear nodesc
local fd "clcrmrte d83 d84 d85 d86 d87 clprbarr clprbcon clprbpri clavgsen clpolpc"
regress `fd'
pex ex13_9
regress `fd', vce(robust)
pex ex13_9_robust
regress `fd', vce(cluster county)
pex ex13_9_cluster

* Example 13.9 with differences formed by Stata (sp.panel(method="fd"))
xtset county year
regress D.(lcrmrte d82 d83 d84 d85 d86 d87 lprbarr lprbconv lprbpris lavgsen lpolpc), noconstant
pex sec13_9_fd

parity_close
