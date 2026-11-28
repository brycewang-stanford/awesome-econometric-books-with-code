* Extensions (2024), Section 5: multi-score RD designs -- Stata reference
* run of the authors' CIT_2024_CUP_multiscore-nongeo.do (Ser Pilo Paga:
* SISBEN and SABER 11 scores) and CIT_2024_CUP_multiscore-geo.do (Keele
* and Titiunik 2015, a geographic RD in New Jersey).
clear all
do cit_setup.do
parity_open ch16

*--- Non-geographic application ---------------------------------------------
use "$cit/CIT_2024_CUP_multiscore-nongeo.dta", clear

* Snippet 33  rdms at three boundary points
gen p1 = .
gen p2 = .
replace p1 = 0  in 1
replace p2 = 0  in 1
replace p1 = 30 in 2
replace p2 = 0  in 2
replace p1 = 0  in 3
replace p2 = 50 in 3
rdms spadies_any running_sisben running_saber11 tr, cvar(p1 p2)
prmc ex16_33

* Snippet 34  What rdms does: rdrobust on the signed distance to (30, 0)
gen double dist = sqrt((running_sisben - 30)^2 + (running_saber11 - 0)^2)
replace dist = dist * (2 * tr - 1)
rdrobust spadies_any dist
prd ex16_34

* Snippets 35-37  The perpendicular distance to the boundary
gen aux1 = abs(running_sisben)
gen aux2 = abs(running_saber11)
egen double xnorm = rowmin(aux1 aux2) if running_sisben >= 0 & running_saber11 >= 0
replace xnorm = aux1 if running_sisben <= 0 & running_saber11 >= 0
replace xnorm = aux2 if running_sisben >= 0 & running_saber11 <= 0
replace xnorm = sqrt(running_sisben^2 + running_saber11^2) if running_sisben <= 0 & running_saber11 <= 0
replace xnorm = xnorm * (2 * tr - 1)
replace xnorm = . if running_sisben == . | running_saber11 == .
rdrobust spadies_any xnorm
prd ex16_37

* Snippet 38  rdms with the perpendicular distance
rdms spadies_any running_sisben running_saber11 tr, cvar(p1 p2) xnorm(xnorm)
prmc ex16_38

*--- Geographic application --------------------------------------------------
use "$cit/CIT_2024_CUP_multiscore-geo.dta", clear

* Table 11  Descriptive statistics for the Keele and Titiunik data
psum sec16_11_tab e2008g treated latitude longitude age black hisp dem female ///
    dist1 dist2 dist3 perp_dist

* Distances are negative for the control units
foreach x of varlist dist1 dist2 dist3 perp_dist {
    replace `x' = (-1) * `x' if treated == 0
}

* Snippet 39 (5.12)  rdrobust on the chordal distance to b2
rdrobust e2008g dist2
prd ex16_39

* Snippet 40  rdms at the three boundary points
rdms e2008g latitude longitude treated, cvar(lat_cutoff long_cutoff)
prmc ex16_40

* Snippet 41  rdrobust on the perpendicular distance
rdrobust e2008g perp_dist
prd ex16_41
parity_close
