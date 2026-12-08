* Greene, Econometric Analysis (8th ed.), Chapter 9 (ch09.do).
clear all
do gr_setup.do
parity_open ch09

* 9.1 credit card expenditure
grload F9.1
keep if AVGEXP > 0
generate double INC2 = INCOME^2
regress AVGEXP AGE OWNRENT INCOME INC2
pex sec9_1
estat imtest, white
local white = r(chi2_h)
estat hettest
local bp = r(chi2)
estat hettest, rhs iid
pnum sec9_2 white `white' bp_fitted `bp' koenker_rhs r(chi2)
predict double e, residuals
regress AVGEXP AGE OWNRENT INCOME INC2, vce(robust)
pex sec9_1_hc1
regress AVGEXP AGE OWNRENT INCOME INC2, vce(hc2)
pex sec9_1_hc2
regress AVGEXP AGE OWNRENT INCOME INC2, vce(hc3)
pex sec9_1_hc3

* 9.3 WLS and FGLS
generate double w1 = 1/INCOME
generate double w2 = 1/INCOME^2
regress AVGEXP AGE OWNRENT INCOME INC2 [aweight = w1]
pex sec9_3_wls1
regress AVGEXP AGE OWNRENT INCOME INC2 [aweight = w2]
pex sec9_3_wls2
generate double lne2 = ln(e^2)
generate double lninc = ln(INCOME)
regress lne2 lninc
pex sec9_3_aux
predict double zg
generate double wf = 1/exp(zg)
regress AVGEXP AGE OWNRENT INCOME INC2 [aweight = wf]
pex sec9_3_fgls

* 9.4 groupwise heteroscedasticity, OECD gasoline
grload F9.2
encode COUNTRY, generate(cid)
xtset cid YEAR
regress LGASPCAR LINCOMEP LRPMG LCARPCAP
pex sec9_4_ols
xtgls LGASPCAR LINCOMEP LRPMG LCARPCAP, panels(heteroskedastic)
pex sec9_4_fgls
xtgls LGASPCAR LINCOMEP LRPMG LCARPCAP, panels(heteroskedastic) igls
pex sec9_4_igls

parity_close
