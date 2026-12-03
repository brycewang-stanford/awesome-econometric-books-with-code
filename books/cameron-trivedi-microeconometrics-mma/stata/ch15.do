* Cameron and Trivedi, Chapter 15 -- multinomial models: multinomial and
* conditional logit (mma15p1mnl.do) and nested logit (mma15p2gev.do), on the
* fishing-mode data (1 beach, 2 pier, 3 private boat, 4 charter boat).
clear all
do mma_setup.do
parity_open ch15
local vars mode price crate dbeach dpier dprivate dcharter pbeach ppier pprivate pcharter qbeach qpier qprivate qcharter income

* ---- 15.2.1 Table 15.2: multinomial logit on income ----
infile `vars' using "$mma/Nldata.asc", clear
gen ydiv1000 = income/1000
mlogit mode ydiv1000, baseoutcome(1)
pexall ex15_2_mlogit
psc ex15_2_mlogit_ll e(ll)
predict p1 p2 p3 p4
forvalues j = 1/4 {
    quietly summarize p`j'
    local m`j' = r(mean)
}
pnum sec15_2_mlogit_pbar p1 `m1' p2 `m2' p3 `m3' p4 `m4'
* marginal effects of income at the mean (mfx compute, dydx predict(outcome(j)))
forvalues j = 1/4 {
    margins, dydx(ydiv1000) predict(outcome(`j')) atmeans
    matrix T = r(table)
    file write pfile "sec15_2_mlogit_mem,o`j'," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n
}
* average marginal effects by a finite difference of 0.0001
replace ydiv1000 = ydiv1000 + 0.0001
predict q1 q2 q3 q4
forvalues j = 1/4 {
    gen dp`j' = 10000*(q`j' - p`j')
    quietly summarize dp`j'
    local a`j' = r(mean)
}
pnum sec15_2_mlogit_ame_fd o1 `a1' o2 `a2' o3 `a3' o4 `a4'
replace ydiv1000 = ydiv1000 - 0.0001
* beach versus pier only
keep if mode == 1 | mode == 2
mlogit mode ydiv1000, baseoutcome(1)
pex ex15_2_mlogit_beach_pier, eq(2)

* ---- 15.2.2 conditional logit on price and catch rate (long data) ----
infile `vars' using "$mma/Nldata.asc", clear
gen ydiv1000 = income/1000
gen id = _n
rename (dbeach dpier dprivate dcharter) (d1 d2 d3 d4)
rename (pbeach ppier pprivate pcharter) (p1 p2 p3 p4)
rename (qbeach qpier qprivate qcharter) (q1 q2 q3 q4)
reshape long d p q, i(id) j(alterntv)
clogit d q, group(id)
pex ex15_2_clogit_q
clogit d p, group(id)
pex ex15_2_clogit_p
clogit d p q, group(id)
pex ex15_2_clogit_pq
psc ex15_2_clogit_pq_ll e(ll)
predict p0
* effect on each probability of a price rise of 1 (x 100) and a catch rate
* rise of 0.001 (x 1000) for one alternative at a time
forvalues k = 1/4 {
    replace p = p + 1 if alterntv == `k'
    predict pp`k'
    gen mep`k' = 100*(pp`k' - p0)
    replace p = p - 1 if alterntv == `k'
    replace q = q + 0.001 if alterntv == `k'
    predict pq`k'
    gen meq`k' = 1000*(pq`k' - p0)
    replace q = q - 0.001 if alterntv == `k'
}
forvalues j = 1/4 {
    foreach v in p0 mep1 mep2 mep3 mep4 meq1 meq2 meq3 meq4 {
        quietly summarize `v' if alterntv == `j'
        local s_`v' = r(mean)
    }
    pnum sec15_2_clogit_me_alt`j' p0 `s_p0' mep1 `s_mep1' mep2 `s_mep2' mep3 `s_mep3' mep4 `s_mep4' meq1 `s_meq1' meq2 `s_meq2' meq3 `s_meq3' meq4 `s_meq4'
}

* ---- 15.2.3 conditional logit with alternative dummies and income ----
forvalues j = 2/4 {
    gen dum`j' = alterntv == `j'
    gen d`j'y = dum`j'*ydiv1000
}
clogit d dum2 dum3 dum4 d2y d3y d4y, group(id)
pex ex15_2_clogit_income
clogit d dum2 dum3 dum4 p q, group(id)
pex ex15_2_clogit_dummies_pq
clogit d p q dum2 dum3 dum4 d2y d3y d4y, group(id)
pex ex15_2_clogit_mixed
psc ex15_2_clogit_mixed_ll e(ll)

* ---- 15.6.3 nested logit: shore (beach, pier) and boat (private, charter) ----
nlogitgen type = alterntv(shore: 1 | 2, boat: 3 | 4)
gen dshore = type == 1
gen dshorey = dshore*ydiv1000
* The unrestricted nested logit does not converge: the book's own log
* (mma15p2gev.txt, Stata 8) ends in repeated "BFGS stepping has contracted",
* and Stata 18's RUM-consistent nlogit, with dshore and dshorey acting at the
* type level, stops after 168 iterations at log L = -1211.4387 ("flat region
* encountered"). Only the restricted model (both dissimilarity parameters 1),
* a conditional logit, is compared.
clogit d p q dshore dshorey, group(id)
pex ex15_6_clogit
psc ex15_6_clogit_ll e(ll)

parity_close
