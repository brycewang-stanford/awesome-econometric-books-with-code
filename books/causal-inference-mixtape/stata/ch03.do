* Cunningham, Causal Inference: The Mixtape (2021), Chapter 3 -- the book's code.
* Both examples are simulations with Stata's random number generator, so there
* is no parity check: see ../ch03_directed_acyclic_graphs.py.
version 18
clear
set more off

* 3.1 Gender discrimination and the collider occupation (collider_discrimination.do)
set obs 10000
generate female = runiform() >= 0.5
generate ability = rnormal()
generate discrimination = female
generate occupation = (1) + (2)*ability + (0)*female + (-2)*discrimination + rnormal()
generate wage = (1) + (-1)*discrimination + (1)*occupation + 2*ability + rnormal()
regress wage discrimination
regress wage discrimination occupation
regress wage discrimination occupation ability

* 3.2 Movie stars (moviestar.do)
clear
set seed 3444
set obs 2500
generate beauty = rnormal()
generate talent = rnormal()
gen score = (beauty + talent)
egen c85 = pctile(score), p(85)
gen star = (score >= c85)
label variable star "Movie star"
twoway (scatter beauty talent, mcolor(black) msize(small) msymbol(smx)), ytitle(Beauty) xtitle(Talent) subtitle(Aspiring actors and actresses) by(star, total)
