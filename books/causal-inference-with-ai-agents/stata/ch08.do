* Chapter 8. When Experiments Break: Noncompliance, Attrition and Interference
* https://brycewang-stanford.github.io/statspai-book/chapters/08-broken-experiments.html
* Run from the book's folder.
cd data/ch08

* --- The complier average effect ---
use thornton_hiv, clear
keep if site == 3 & !missing(got, any)
generate followed = !missing(numcond)
ivregress 2sls numcond (got = any) if followed, vce(robust) small
estat firststage

* --- Attrition ---
tabulate any followed, row chi2

* community command: ssc install leebounds
leebounds numcond any, select(followed)
