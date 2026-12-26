* Chapter 23. Difference-in-Differences
* https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html
* Run from the book's folder.
cd data/ch23

* --- The 2x2 ---
use medicaid23, clear
keep if inlist(year, 2013, 2014)
didregress (rate) (treated) [aweight=set_wt], group(state_id) time(year)

* --- All eleven years ---
use medicaid23, clear
xtset county_code year
xtdidregress (rate) (treated) [aweight=set_wt], group(state_id) time(year)

* --- Two tests, one file, two verdicts ---
estat ptrends
estat granger

* --- In StatsPAI, Stata and R ---
use ddd23, clear
keep if inlist(year, 2013, 2014)
regress rate i.expand##i.post##i.poor [aweight=set_wt], vce(cluster state_id)

* --- In Stata and in R ---
use dose23, clear
quietly summarize change if dose == 0
scalar base = r(mean)
quietly regress change c.dose##c.dose##c.dose if dose > 0, vce(robust)
margins, expression(predict(xb) - scalar(base))
margins, dydx(dose) vce(unconditional)
