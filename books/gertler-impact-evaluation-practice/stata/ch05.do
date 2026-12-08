* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 5 (ch05.do).
* Instrumental variables: Examples 5-7 of the World Bank do-file and the
* promotion tables of Beiser-McGrath's 04_instrumental-variables.R (CR2).
clear all
do iep_setup.do
parity_open ch05

use "$data", clear
drop eligible

* Example 5: ITT
regress health_expenditures treatment_locality if round==1, cl(locality_identifier)
pex ex5_1_itt

* Example 6: LATE. The do-file's ivreg divides by N - K, as sp.ivreg does:
* that is ivregress 2sls, small (without small, ivregress divides by N).
ivregress 2sls health_expenditures (enrolled = treatment_locality) if round==1, first small
pex ex5_2_late
regress enrolled treatment_locality if round==1
pterm ex5_2_first treatment_locality

* randomized promotion
use "$data", clear
drop eligible treatment_locality enrolled

* Table 5.1-5.2 (R: lm_robust with clusters = CR2)
regress enrolled_rp promotion_locality if round==1, vce(hc2 locality_identifier)
pex ex5_3_enroll
regress health_expenditures promotion_locality if round==0, vce(hc2 locality_identifier)
pex ex5_3_base
regress health_expenditures promotion_locality if round==1, vce(hc2 locality_identifier)
pex ex5_3_follow

* Example 7
ivregress 2sls health_expenditures (enrolled_rp = promotion_locality) if round==1, first small
pex ex5_4_iv
ivregress 2sls health_expenditures (enrolled_rp = promotion_locality) $X if round==1, first small
pex ex5_4_iv_cov
regress enrolled_rp promotion_locality if round==1
pex ex5_4_first

parity_close
