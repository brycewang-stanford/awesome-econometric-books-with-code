* Wooldridge, Introductory Econometrics (7e), Chapter 6 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch06.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch06

* Example 6.1: beta coefficients
bcuse hprice2, clear nodesc
regress price nox crime rooms dist stratio, beta
pex ex6_1
matrix eb = e(beta)
psc ex6_1_beta_nox     eb[1,1]
psc ex6_1_beta_crime   eb[1,2]
psc ex6_1_beta_rooms   eb[1,3]
psc ex6_1_beta_dist    eb[1,4]
psc ex6_1_beta_stratio eb[1,5]

* Example 6.2: quadratic in rooms
gen ldist  = log(dist)
gen roomsq = rooms^2
regress lprice lnox ldist rooms roomsq stratio
pex ex6_2
psc ex6_2_turn (-_b[rooms]/(2*_b[roomsq]))

* Example 6.3: interaction between prior GPA and attendance
bcuse attend, clear nodesc
gen priGPAsq = priGPA^2
gen ACTsq = ACT^2
gen priGPA_atndrte = priGPA*atndrte
regress stndfnl atndrte priGPA ACT priGPAsq ACTsq priGPA_atndrte
pex ex6_3
lincom atndrte + 2.59*priGPA_atndrte
psc ex6_3_pe r(estimate)
test atndrte priGPA_atndrte
psc ex6_3_f r(F)

* Example 6.4: CEO compensation, level and log models
bcuse ceosal1, clear nodesc
regress salary sales roe
pex ex6_4_level
psc ex6_4_r2_level e(r2)
psc ex6_4_r2a_level e(r2_a)
regress lsalary lsales roe
pex ex6_4_log
psc ex6_4_r2_log e(r2)
psc ex6_4_r2a_log e(r2_a)

* Examples 6.5 and 6.6: confidence and prediction intervals
bcuse gpa2, clear nodesc
regress colgpa sat hsperc hsize hsizesq
pex ex6_5
lincom _cons + 1200*sat + 30*hsperc + 5*hsize + 25*hsizesq
psc ex6_5_yhat r(estimate)
psc ex6_5_se r(se)
psc ex6_6_se_pred sqrt(r(se)^2+e(rmse)^2)
gen sat0 = sat - 1200
gen hsperc0 = hsperc - 30
gen hsize0 = hsize - 5
gen hsizesq0 = hsizesq - 25
regress colgpa sat0 hsperc0 hsize0 hsizesq0
pex ex6_5_recentered

* Example 6.7: predicting y from a log model
bcuse ceosal2, clear nodesc
regress lsalary lsales lmktval ceoten
pex ex6_7
local ls = log(5000)
local lm = log(10000)
lincom _cons + `ls'*lsales + `lm'*lmktval + 10*ceoten
psc ex6_7_lyhat r(estimate)
predict lsalhat, xb
predict uhat, residuals
gen mhat = exp(lsalhat)
gen expu = exp(uhat)
quietly summarize expu
psc ex6_7_alpha_smear r(mean)
regress salary mhat, noconstant
pex ex6_7_alpha_reg

* Example 6.8: R-squared in levels
correlate salary mhat
psc ex6_8_r2_log r(rho)^2
regress salary sales mktval ceoten
pex ex6_8_level
psc ex6_8_r2_level e(r2)

parity_close
