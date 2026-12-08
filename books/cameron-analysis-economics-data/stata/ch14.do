* Cameron, Analysis of Economics Data (2022)
* Chapter 14 -- regression with indicator variables (aed_ch14.do).
clear all
do aed_setup.do
parity_open ch14

use "$dd/AED_EARNINGS_COMPLETE.DTA", clear
psumm sec14_1_summ earnings gender education genderbyeduc age genderbyage hours genderbyhours dself dprivate dgovt

* --- 14.2 single indicator
psumm sec14_2_female earnings if gender == 1
psumm sec14_2_male earnings if gender == 0
regress earnings gender, vce(robust)
pex sec14_2_rob
ttest earnings, by(gender) unequal
ptt sec14_2_ttest_uneq
regress earnings gender
pex sec14_2_ols
ttest earnings, by(gender)
ptt sec14_2_ttest

* --- 14.3 interactions (Table 14.3)
regress earnings gender, vce(robust)
pex sec14_3_d_only
pfit sec14_3_d_only_fit
test gender
ptest sec14_3_d_only_test F
regress earnings gender education, vce(robust)
pex sec14_3_d_ed
pfit sec14_3_d_ed_fit
test gender
ptest sec14_3_d_ed_test F
regress earnings gender education genderbyeduc, vce(robust)
pex sec14_3_d_ed_dbyed
pfit sec14_3_d_ed_dbyed_fit
test gender genderbyeduc
ptest sec14_3_d_ed_dbyed_test F
regress earnings gender education genderbyeduc age hours, vce(robust)
pex sec14_3_d_controls
pfit sec14_3_d_controls_fit
test gender genderbyeduc
ptest sec14_3_d_controls_test F
regress earnings gender genderbyeduc education age hours genderbyage genderbyhours, vce(robust)
pex sec14_3_d_full_int
pfit sec14_3_d_full_int_fit
test gender genderbyeduc genderbyage genderbyhours
ptest sec14_3_d_full_int_test F

regress earnings gender education age hours if gender==1, vce(robust)
pex sec14_3_women
regress earnings gender education age hours if gender==0, vce(robust)
pex sec14_3_men

* --- 14.4 type of worker (Table 14.4)
regress earnings dself dprivate dgovt, noconstant vce(robust)
pex sec14_4_noint_rob
regress earnings dself dprivate dgovt, noconstant
pex sec14_4_noint
foreach v in dself dprivate dgovt {
    quietly mean earnings if `v'==1
    pnum sec14_4_means `v' _b[earnings]
}
regress earnings age education, vce(robust)
pex sec14_4_noindic
pfit sec14_4_noindic_fit
regress earnings age education dprivate dgovt, vce(robust)
pex sec14_4_noself
pfit sec14_4_noself_fit
test dprivate dgovt
ptest sec14_4_noself_test F
regress earnings age education dself dgovt, vce(robust)
pex sec14_4_noprivate
pfit sec14_4_noprivate_fit
test dself dgovt
ptest sec14_4_noprivate_test F
regress earnings age education dself dprivate, vce(robust)
pex sec14_4_nogovt
pfit sec14_4_nogovt_fit
test dself dprivate
ptest sec14_4_nogovt_test F
regress earnings age education dself dprivate dgovt, noconstant vce(robust)
pex sec14_4_noint2
test (dself=dprivate) (dself=dgovt)
ptest sec14_4_noint2_test1 F
test (dself=dprivate) (dprivate=dgovt)
ptest sec14_4_noint2_test2 F

regress earnings dprivate dgovt, vce(robust)
pex sec14_4_noreg1
regress earnings dself dprivate dgovt, noconstant vce(robust)
pex sec14_4_noreg2

* one-way ANOVA
generate typeworker = 1*dself + 2*dprivate + 3*dgovt
forvalues t = 1/3 {
    psumm sec14_4_type`t' earnings if typeworker == `t'
}
anova earnings typeworker
pnum sec14_4_anova F e(F) p Ftail(e(df_m),e(df_r),e(F))

parity_close
