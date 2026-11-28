* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 2 --
* Stata reference run. page13.do from the MHE Data Archive, and Tables 2.2.1-
* 2.2.2 from the STAR data with krueger.do's percentile scores and class ids
* (stata/star_prep.do). Run `python mhe_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
parity_open ch02

* The table on p. 13: health of people who were and were not hospitalized
* (page13.do; NHIS 2005)
use "$mhe/nhis_13", clear
keep if phstat <= 5 & phospy <= 2
gen health = 6 - phstat
ttest health, by(phospy)
psc sec2_1_n_hosp     r(N_1)
psc sec2_1_n_nohosp   r(N_2)
psc sec2_1_mean_hosp  r(mu_1)
psc sec2_1_mean_nohosp r(mu_2)
psc sec2_1_sd_hosp    r(sd_1)
psc sec2_1_sd_nohosp  r(sd_2)
psc sec2_1_diff       r(mu_1) - r(mu_2)
psc sec2_1_se         r(se)
psc sec2_1_t          r(t)

* Tennessee STAR, kindergarten
do star_prep.do
gen small = cltypek == 1
gen regaide = cltypek == 3
gen whiteasian = inlist(srace, 1, 3) if srace < .
gen freelunch = sesk == 1 if sesk < .
gen age85 = 1985 + 8/12 - (sbirthy + (sbirthq - 0.5)/4)
gen attrit = star3 != 1
gen whitetch = tracek == 1 if tracek < .
gen masters = hdegk >= 3 if hdegk < .

* Table 2.2.1  Treatment and control characteristics: means by class type
* and the p-value of the test that the three means are equal
local i = 0
foreach v in freelunch whiteasian age85 attrit cs pscore {
    local ++i
    forvalues c = 1/3 {
        sum `v' if cltypek == `c'
        psc ex2_2_1_`v'_`c' r(mean)
    }
    reg `v' i.cltypek
    testparm i.cltypek
    psc ex2_2_1_`v'_p r(p)
}

* Table 2.2.2  Experimental estimates of the effect of class size assignment
* on test scores; standard errors clustered by (imputed) class
reg pscore small regaide, cluster(classid)
pex ex2_2_2_c1
reg pscore i.schidkn small regaide, cluster(classid)
pex ex2_2_2_c2
reg pscore i.schidkn small regaide whiteasian female freelunch, cluster(classid)
pex ex2_2_2_c3
reg pscore i.schidkn small regaide whiteasian female freelunch whitetch totexpk masters, cluster(classid)
pex ex2_2_2_c4

parity_close
