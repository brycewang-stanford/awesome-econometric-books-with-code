* Chapter 6. Regression in Experiments
* https://brycewang-stanford.github.io/statspai-book/chapters/06-regression-in-experiments.html
* Run from the book's folder.
cd data/ch06

* --- In StatsPAI, Stata and R: sp.regress and sp.ancova; regress with vce(robust); feols and lm_lin ---
use thornton, clear
keep if district == "Rumphi"

* additive
regress got any age male distvct hiv2004, vce(hc2)

* interacted (Lin): centre the covariates on the estimation sample, then interact
foreach v in age male distvct hiv2004 {
    summarize `v' if e(sample), meanonly
    generate `v'_c = `v' - r(mean)
}
regress got i.any##c.(age_c male_c distvct_c hiv2004_c), vce(hc2)
