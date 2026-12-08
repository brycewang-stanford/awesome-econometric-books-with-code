* Cunningham, Causal Inference: The Remix (2026), Chapter 9 -- Stata reference run.
* The book's equivalence.do, equivalence2.do and na.do plus the export lines.
* na.do: the simulated firms are read from the NumPy draws (rmx_data.py), not drawn here.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
parity_open ch09

* 9.2 Four averages and three subtractions (equivalence.do)
use "$remix/castle.dta", clear
xtset sid year
drop if effyear==2005 | effyear==2007 | effyear==2008 | effyear==2009
drop    post
gen     post = 0
replace post = 1 if year>=2006
gen     treat = 0
replace treat = 1 if effyear==2006
egen y11 = mean(l_homicide) if post==1 & treat==1
egen y10 = mean(l_homicide) if post==0 & treat==1
egen ey11 = max(y11)
egen ey10 = max(y10)
egen y01 = mean(l_homicide) if post==1 & treat==0
egen y00 = mean(l_homicide) if post==0 & treat==0
egen ey01 = max(y01)
egen ey00 = max(y00)
gen double did = (ey11 - ey10) - (ey01 - ey00)
sum did
pnum sec9_2_four ey11 ey11[1] ey10 ey10[1] ey01 ey01[1] ey00 ey00[1] did did[1]
xi: reg l_homicide post treat i.post*i.treat, cluster(state)
pex sec9_2_reg

* equivalence2.do
keep if year==2006 | year==2005
reg l_homicide post##treat, cluster(sid)
pex sec9_2_eq_ols
xtreg l_homicide c.treat#c.post i.year, fe vce(cluster sid)
pex sec9_2_eq_twfe
preserve
    keep sid year l_homicide prison treat
    reshape wide l_homicide prison, i(sid) j(year)
    gen diff = l_homicide2006 - l_homicide2005
    reg diff treat, vce(cluster sid)
    pex sec9_2_eq_diff
restore

* 9.3 No anticipation (na.do), on the NumPy draws
import delimited "$remix/csv/no_anticipation.csv", clear asdouble
gen     delta_c = y1_c - y0
gen     delta_d = y1_d - y0
egen att_c = mean(delta_c) if year>=1991 & group==1
egen att_d = mean(delta_d) if year>=1991 & group==1
su att_c att_d
quietly su att_c
local ac = r(mean)
quietly su att_d
pnum sec9_3_att att_c `ac' att_d r(mean)
regress y_c group##post, robust
pex sec9_3_c
regress y_d group##post, robust
pex sec9_3_d
regress y_c group##post_na if year>=1991, robust
pex sec9_3_c_na
regress y_d group##post_na if year>=1991, robust
pex sec9_3_d_na

parity_close
