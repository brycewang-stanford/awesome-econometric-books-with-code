* Cunningham, Causal Inference: The Remix (2026), Chapter 4 -- Stata reference run.
* The book's three simulations, estimated on the NumPy draws that rmx_data.py
* writes to $remix/csv (Stata's random numbers cannot be reproduced in Python).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
parity_open ch04

* 4.2 Backdoor criterion: college and earnings
import delimited using "$remix/csv/dag_college.csv", clear asdouble
reg earnings college, robust
pex sec4_2_naive
reg earnings college income, robust
pex sec4_2_backdoor

* 4.3 Movie stars and colliders
import delimited using "$remix/csv/movie_stars.csv", clear asdouble
gen double score = (beauty + talent)
egen double c85 = pctile(score), p(85)
gen star = (score >= c85)
label variable star "Movie star"
twoway (scatter beauty talent, mcolor(black) msize(small) msymbol(smx)), ytitle(Beauty) xtitle(Talent) subtitle(Aspiring actors and actresses) by(star, total)
reg beauty talent
pex sec4_3_stars_all
reg beauty talent star
pex sec4_3_stars_star

* 4.3 Discrimination and collider bias
import delimited using "$remix/csv/discrimination.csv", clear asdouble
regress wage discrimination
pex sec4_3_disc_1
regress wage discrimination occupation
pex sec4_3_disc_2
regress wage discrimination occupation ability
pex sec4_3_disc_3

parity_close
