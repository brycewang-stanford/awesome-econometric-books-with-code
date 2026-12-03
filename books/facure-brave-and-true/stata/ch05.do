* Facure, Chapter 5 -- The Unreasonable Effectiveness of Linear Regression (ch05.do).
clear all
do fb_setup.do
parity_open ch05

fbcsv online_classroom.csv
keep if format_blended == 0
regress falsexam format_ol
pex ex5_1
local b1 = _b[format_ol]
local b0 = _b[_cons]
correlate falsexam format_ol, covariance
pnum ex5_2 slope `b1' intercept `b0' kappa r(cov_12)/r(Var_2)

fbcsv wage.csv
egen nmiss = rowmiss(_all)
keep if nmiss == 0
gen loghwage = log(wage/hours)
regress loghwage educ
pex ex5_3

regress educ IQ exper tenure age married black south urban sibs brthord meduc feduc
predict t_tilde, residuals
correlate t_tilde lhwage, covariance
pnum ex5_4_fwl kappa r(cov_12)/r(Var_1)
regress lhwage educ IQ exper tenure age married black south urban sibs brthord meduc feduc
pex ex5_4

parity_close
