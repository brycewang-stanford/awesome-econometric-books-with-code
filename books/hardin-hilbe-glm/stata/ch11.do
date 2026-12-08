* Hardin and Hilbe (2018), Chapter 11 -- the problem of overdispersion (overdis.do).
clear all
do hh_setup.do
parity_open ch11

* 11.1 simulated grouped binomial data (drawn in Python)
import delimited using "$sim/overdis.csv", clear asdouble
glm y x1 x2 x3, family(binomial d) nolog $tight
pglm ex11_1, noll
glm y x2 x3, family(binomial d) nolog $tight
pglm ex11_1_omit, noll
glm y1 x1 x2 x3 x23, family(binomial d) nolog $tight
pglm ex11_1_int, noll
glm y1 x1 x2 x3, family(binomial d) nolog $tight
pglm ex11_1_noint, noll

* 11.1 GlogitSim: 100 replications (drawn in Python), mean estimates
import delimited using "$sim/overdis_mc.csv", clear asdouble
tempfile mc
save `mc'
matrix R = J(100, 5, .)
forvalues r = 1/100 {
    quietly use `mc' in `=(`r'-1)*10000+1'/`=`r'*10000', clear
    quietly glm y x1 x2 x3, family(binomial d) $tight
    matrix R[`r',1] = _b[x1], _b[x2], _b[x3], _b[_cons], e(dispers_p)
}
clear
svmat R
summarize
quietly summarize R1
local m1 = r(mean)
quietly summarize R2
local m2 = r(mean)
quietly summarize R3
local m3 = r(mean)
quietly summarize R4
local m4 = r(mean)
quietly summarize R5
pnum ex11_1_mc x1 `m1' x2 `m2' x3 `m3' cons `m4' disp r(mean)

* 11.2 scaling of standard errors: the heart data
use "$hh/heart01", clear
glm death anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial) irls scale(x2) eform nolog $irtight
pglm ex11_2_x2

* grouped by covariate pattern
egen grp=group(anterior-age4)
drop if grp == .
egen cases = count(grp), by(grp)
egen die = total(death), by(grp)
sort grp
quietly by grp: keep if _n==1
glm die anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial cases) eform nolog $tight
pglm ex11_2_grouped, noll
glm die anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial cases) scale(x2) eform nolog $tight
pglm ex11_2_grouped_x2, noll
glm die anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial cases) link(loglog) scale(x2) eform nolog $tight
pglm ex11_2_grouped_loglog, noll

parity_close
