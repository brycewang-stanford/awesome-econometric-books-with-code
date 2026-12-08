* Guo and Fraser, Propensity Score Analysis, Chapter 11 (Section 11.5).
* Needs rbounds (SSC).
clear all
do gf_setup.do
parity_open ch11

capture program drop prb
program define prb
    * prb <id>: the rows of r(outmat) after rbounds; p-values only where above 1e-12
    args id
    matrix M = r(outmat)
    forvalues k = 1/`=rowsof(M)' {
        pnum `id' thp_`k' M[`k',4] thm_`k' M[`k',5] cip_`k' M[`k',6] cim_`k' M[`k',7]
        if M[`k',2] > 1e-12 pnum `id' sigp_`k' M[`k',2]
        if M[`k',3] > 1e-12 pnum `id' sigm_`k' M[`k',3]
    }
end

use "$psa/ch11/rbtest", clear
rbounds dlead, gamma(1 (1) 4 4.25 5 6)
prb sec11_5_1_rb

use "$psa/ch11/chpt5_2", clear
keep if kuse==1
rename lwss97 y1
keep pm y1
drop if pm == "NA"
tempfile k1
save `k1'
use "$psa/ch11/chpt5_2", clear
keep if kuse==0
rename lwss97 y0
keep pm y0
drop if pm == "NA"
merge 1:1 pm using `k1', keep(match) nogenerate
gen y=y1-y0
drop if y==.
rbounds y, gamma(1 1.3 1.42 1.43 1.44 1.45 1.5 2)
prb sec11_5_2_rb
signrank y1=y0
pnum sec11_5_2_signrank z r(z) n _N
parity_close
