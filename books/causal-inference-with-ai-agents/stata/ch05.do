* Chapter 5. The Completely Randomized Experiment
* https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html
* Run from the book's folder.
cd data/ch05

* --- The estimate and its interval ---
use thornton, clear
keep if district == "Rumphi"
ttest got, by(any) unequal

* --- The randomization test ---
* official Stata
permute any diff = (r(mu_2) - r(mu_1)), reps(10000) seed(2026) nodots: ///
    ttest got, by(any)

* community command: ssc install ritest
ritest any _b[any], reps(10000) seed(2026) nodots: regress got any

* --- Putting the three districts together ---
use thornton, clear
encode district, gen(dist)
regress got i.any##i.dist, vce(hc2)
margins, dydx(any)
