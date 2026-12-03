* Mitchell (2021), Chapter 2 -- continuous predictors: linear.
* The book's do-files are not public; the examples follow the chapter.
clear all
do ivrm_setup.do
parity_open ch02
use "$iv/gss_ivrm", clear

* 2.2 simple linear regression
regress realrinc educ
pex sec2_2_ols
margins, at(educ=(8 12 14 16))
pmg sec2_2_margins

* 2.3 multiple regression, adjusted means
regress realrinc educ age i.female
pex sec2_3_ols
margins, at(educ=(8 12 16))
pmg sec2_3_margins
margins, at(educ=(8 12 16) female=(0 1))
pmg sec2_3_margins_fem
margins, at(educ=(8 12 16)) atmeans
pmg sec2_3_atmeans

* 2.4.4 mean outcome at each level
regress realrinc i.educ
margins educ
pmg sec2_4_means

* 2.5.1 power terms
regress realrinc c.educ##c.educ age i.female
pex sec2_5_quad
regress realrinc c.educ##c.educ##c.educ age i.female
pex sec2_5_cubic
testparm c.educ#c.educ c.educ#c.educ#c.educ
ptest sec2_5_cubic_test F

* 2.5.2 factor variables
regress realrinc c.educ i.educ age i.female
testparm i.educ
ptest sec2_5_factor_test F

parity_close
