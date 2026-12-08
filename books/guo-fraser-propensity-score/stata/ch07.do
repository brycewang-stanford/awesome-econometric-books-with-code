* Guo and Fraser, Propensity Score Analysis, Chapter 7 (Section 7.3).
clear all
do gf_setup.do
parity_open ch07

* 7.3.1
use "$psa/ch7/chpt5_2_original", clear
sort kid
tempfile orig
save `orig'
use "$psa/ch7/chpt5_2ps", clear
merge 1:1 kid using `orig', nogenerate
gen ate_w=1/(1-ps) if kuse==0
replace ate_w=1/ps if kuse==1
gen att_w=ps/(1-ps) if kuse==0
replace att_w=1 if kuse==1
regress lwss97 male black age97 pcged97 mratio96 kuse [pweight=ate_w], vce(cluster pcg_id)
pex sec7_3_1_psw_ate
regress lwss97 male black age97 pcged97 mratio96 kuse [pweight=att_w], vce(cluster pcg_id)
pex sec7_3_1_psw_att
foreach w in ate att {
    foreach v in male black {
        logit `v' kuse [pweight=`w'_w], vce(cluster pcg_id)
        pcoef sec7_3_1_bal kuse `v'_`w'
    }
    foreach v in age97 pcged97 mratio96 {
        regress `v' kuse [pweight=`w'_w], vce(cluster pcg_id)
        pcoef sec7_3_1_bal kuse `v'_`w'
    }
}

* 7.3.2
use "$psa/ch7/survival", clear
local ps married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam chdage1 chdage2 chdage3 cgrage1 cgrage2 cgrage3 CRA47A mental arrest PSH17A sexual provide supervis other ra cidi cgneed
logit aodserv `ps'
pex sec7_3_2_logit
predict double ps3
gen ate_w=1/(1-ps3) if aodserv==0
replace ate_w=1/ps3 if aodserv==1
gen att_w=ps3/(1-ps3) if aodserv==0
replace att_w=1 if aodserv==1
local cox aodserv married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam chdage1 chdage2 chdage3 CRA47A
stset durm, failure(rrpt==1)
stcox `cox', vce(robust) nohr
pex sec7_3_2_cox_unw
stset durm [pweight=ate_w], failure(rrpt==1)
stcox `cox', nohr
pex sec7_3_2_cox_ate
stset durm [pweight=att_w], failure(rrpt==1)
stcox `cox', nohr
pex sec7_3_2_cox_att
pchi2 sec7_3_2_chi2 aodserv married educ pov employ open race chdage cgage CRA47A mental arrest PSH17A maltx ra cidi cgneed
foreach w in ate att {
    foreach v of local ps {
        quietly logit `v' aodserv [pweight=`w'_w]
        pcoef sec7_3_2_bal aodserv `v'_`w'
    }
}
parity_close
