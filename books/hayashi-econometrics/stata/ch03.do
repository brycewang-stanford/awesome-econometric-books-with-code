* Hayashi, Econometrics, Chapter 3: Griliches wage equation, 2SLS and GMM (ch03.do).
clear all
do hy_setup.do
parity_open ch03

import delimited using "$csv/griliches.csv", clear asdouble
gen double age2 = age^2
foreach y in 67 68 69 70 71 73 {
    gen double y`y' = (year == `y')
}

psum sec3_9_summ southern_residence married lives_metro mothers_educ iq_score kww_score year age education experience tenure log_wage
quietly correlate iq_score education
psc sec3_9_corr r(rho)

local X experience tenure southern_residence lives_metro y67 y68 y69 y70 y71 y73
local Z mothers_educ kww_score age married
regress log_wage education `X'
pex sec3_9_ols1
regress log_wage education iq_score `X'
pex sec3_9_ols2
ivregress 2sls log_wage education (iq_score = `Z') `X'
pex sec3_9_2sls
estat overid
psc sec3_9_sargan r(sargan)

ivregress 2sls log_wage education (iq_score = `Z') `X', vce(robust)
pex ex3_1_2sls_robust
ivregress gmm log_wage education (iq_score = `Z') `X'
pex ex3_1_gmm
estat overid
local j1 = r(HansenJ)
psc ex3_1_j `j1'
ivregress liml log_wage education (iq_score = `Z') `X'
pex ex3_1_liml
ivregress gmm log_wage (education iq_score = `Z') `X'
pex ex3_1_gmm_s
estat overid
psc ex3_1_c `j1' - r(HansenJ)
* Hayashi's C (both J statistics with the full model's S): ivreg2 (SSC), orthog()
ivreg2 log_wage education (iq_score = `Z') `X', gmm2s robust orthog(education)
psc ex3_1_c_orthog e(cstat)

local V experience tenure southern_residence lives_metro age age2 married
regress log_wage education `V'
pex sec3_9_vig1
regress log_wage education iq_score `V'
pex sec3_9_vig2
ivregress 2sls log_wage education (iq_score = kww_score mothers_educ) `V'
pex sec3_9_vig3

parity_close
