* Chapter 18: estimating average treatment effects.
clear all
do wcs_setup.do
parity_open ch18

* Example 18.2  Job training: propensity score as a control
use "$wcs/jtrain2", clear
probit train re74 re75 age agesq nodegree married black hisp
pex ex18_2_probit
predict double propensity, p
reg re78 train propensity
pex ex18_2_psreg
reg re78 train re74 re75 age agesq nodegree married black hisp
pex ex18_2_ols
reg re78 train
pex ex18_2_simple
sum propensity
gen double wp = train*(propensity - r(mean))
reg re78 train propensity wp
pex ex18_2_inter

* Example 18.3  Effect of seven years of schooling on fertility
use "$wcs/fertil2", clear
reg children educ7 age agesq evermarr urban electric tv
pex ex18_3_ols
ivregress 2sls children (educ7 = frsthalf) age agesq evermarr urban electric tv, small
endoglast
pex ex18_3_iv
probit educ7 frsthalf age agesq evermarr urban electric tv
pex ex18_3_probit
predict double propensity, p
ivregress 2sls children (educ7 = propensity) age agesq evermarr urban electric tv, small
endoglast
pex ex18_3_ivp
ivregress 2sls children (educ7 = propensity) age agesq evermarr urban electric tv, small vce(robust)
endoglast
pex ex18_3_ivp_robust

parity_close
