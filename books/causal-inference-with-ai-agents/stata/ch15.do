* Chapter 15. The Propensity Score: Matching and Weighting
* https://brycewang-stanford.github.io/statspai-book/chapters/15-propensity-score.html
* Run from the book's folder.
cd data/ch15

* --- Matching ---
use nsw15, clear
teffects psmatch (re78) (treat age educ black hisp married nodegree re74k re75k), atet
tebalance summarize

* --- Weighting ---
* Stata declines: r(322), as the book explains
capture noisily teffects ipw (re78) (treat age educ black hisp married nodegree re74k re75k), atet

quietly logit treat age educ black hisp married nodegree re74k re75k
predict double ps, pr
generate double w = cond(treat == 1, 1, ps / (1 - ps))
regress re78 treat [pweight = w], vce(robust)
