* Chapter 9. Online Experiments: A/B Tests at Scale
* https://brycewang-stanford.github.io/statspai-book/chapters/09-online-experiments.html
* Run from the book's folder.
cd data/ch09

* --- Variance reduction ---
use ab09, clear

* CUPED in two steps
quietly regress minutes minutes_before
scalar theta = _b[minutes_before]
quietly summarize minutes_before
generate minutes_cuped = minutes - theta * (minutes_before - r(mean))
ttest minutes_cuped, by(new_ranking) unequal

* the same adjustment in one step
regress minutes new_ranking minutes_before, vce(hc2)

* --- The sample-ratio check ---
* chi-square from the counts
scalar chi2 = (10087 - 9802)^2 / 9802 + (9517 - 9802)^2 / 9802
display "chi2(1) = " %7.4f chi2 "   p = " %9.2e chi2tail(1, chi2)

* or the exact binomial test
bitesti 19604 9517 0.5

* --- Sequential designs ---
gsbounds, nlooks(5) efficacy(obfleming)
