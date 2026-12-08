* Huber, Causal Analysis (2023), Chapter 9 -- Stata reference run.
* The author's Stata code for R examples 44-47 (original/causal_analysis_stata_code.do)
* plus the export lines. retired is 0/1 in the data written by hca_data.py
* (the author's CSV has TRUE/FALSE). Example 48 has no Stata code.
* Packages: rdrobust, rddensity, lpdensity (SSC).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
capture program drop rdexport
program define rdexport
    args id
    pnum `id' tau_cl e(tau_cl) se_cl e(se_tau_cl) tau_bc e(tau_bc) se_rb e(se_tau_rb) h e(h_l) b e(b_l) N_h_l e(N_h_l) N_h_r e(N_h_r)
end
parity_open ch09

* 44 sharp RDD (US Senate elections)
import delimited "$hca/csv/rdrobust_RDsenate.csv", clear asdouble
gen Y = vote
gen R = margin
rdrobust Y R
rdexport ex9_44
rdplot Y R

* 45 manipulation test of the running variable
rddensity R
pnum ex9_45 T_q e(T_q) pv_q e(pv_q) h_l e(h_l) h_r e(h_r) N_h_l e(N_h_l) N_h_r e(N_h_r)

* 46 fuzzy RDD (retirement and consumption)
import delimited "$hca/csv/rcp.csv", clear asdouble
gen Y = cn
gen R = elig_year
gen D = retired
rdrobust Y R, fuzzy(D)
rdexport ex9_46

* 47 fuzzy regression kink design (equalization grants)
import delimited "$hca/csv/rkd.csv", clear asdouble
gen y = pers_total
gen r = forcing
gen d = costequalgrants
rdrobust y r, fuzzy(d) deriv(1) p(1)
rdexport ex9_47

parity_close
