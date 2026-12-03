* Facure, Chapter 7 -- Beyond Confounders (ch07.do).
clear all
do fb_setup.do
parity_open ch07

fbcsv collections_email.csv
regress payments email
pex ex7_1
regress email credit_limit risk_score
predict res_email, residuals
regress payments credit_limit risk_score
predict res_payments, residuals
regress res_payments res_email
lincom res_email
plc ex7_2
* np.var divides by n
local out
foreach v in payments res_payments email res_email {
    quietly summarize `v'
    local val = r(Var)*(r(N)-1)/r(N)
    local out `out' var_`v' `val'
}
pnum ex7_2_var `out'
regress payments email credit_limit risk_score
pex ex7_3

fbcsv hospital_treatment.csv
regress days treatment
pex ex7_4
regress days treatment if hospital == 0
pex ex7_5
regress days treatment if hospital == 1
pex ex7_6
regress days treatment severity
pex ex7_7
regress days treatment severity hospital
pex ex7_8
quietly summarize treatment
local vt = r(Var)*(r(N)-1)/r(N)
regress treatment severity hospital
predict res_treatment, residuals
regress days severity hospital
predict res_days, residuals
regress res_days res_treatment
lincom res_treatment
plc ex7_9
local se = _se[res_treatment]
quietly summarize res_treatment
pnum ex7_9_var var_treatment `vt' var_res_treatment r(Var)*(r(N)-1)/r(N) se_by_hand `se'

fbcsv collections_email.csv
regress payments email credit_limit risk_score
pex ex7_10
regress payments email credit_limit risk_score opened agreement
pex ex7_11

parity_close
