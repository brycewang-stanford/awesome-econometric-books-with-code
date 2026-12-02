* 陈强《计量经济学及Stata应用》第2版, Chapter 16: Regression discontinuity
* (Chapter_16.do). The rdplot and the density plot are left out; rddensity
* runs without plot.
clear all
do cq_setup.do
parity_open ch16

use "$cq/rdrobust_senate.dta", clear
psum sec16_1_summ year margin vote class termshouse termssenate dopen population ///
    presdemvoteshlag1 demvoteshlag1 demvoteshlag2 demvoteshfor1 demwinprv1 demwinprv2 dmidterm dpresdem

rdrobust vote margin
prd sec16_2_default
rdrobust vote margin, all
prd sec16_2_all

rdrobust vote margin, kernel(uniform) all
prd sec16_3_uniform

rdrobust vote margin, bwselect(msetwo) all
prd sec16_3_msetwo
rdrobust vote margin, bwselect(cerrd) all
prd sec16_3_cerrd
rdrobust vote margin, bwselect(certwo) all
prd sec16_3_certwo

rdrobust vote margin, all covs(class termshouse termssenate)
prd sec16_4_covs

rdrobust population margin, all
prd sec16_5_population

* Manipulation test
rddensity margin
prdens sec16_6_rddensity

parity_close
