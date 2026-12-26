* Chapter 13. The Experimental Benchmark: How Far Off Is Observational Data?
* https://brycewang-stanford.github.io/statspai-book/chapters/13-experimental-benchmark.html
* Run from the book's folder.
cd data/ch13

* --- The experimental estimate ---
use nsw13, clear
ttest re78 if grp <= 1, by(treat) unequal

* --- The naive comparison ---
ttest re78 if grp == 1 | grp == 2, by(treat) unequal

* --- The regressions ---
local x age educ black hisp married nodegree re74 re75
quietly regress re78 treat `x' if grp <= 1, vce(hc2)
display e(N)
lincom treat
quietly regress re78 treat `x' if grp == 1 | grp == 2, vce(hc2)
display e(N)
lincom treat
quietly regress re78 treat `x' if grp == 1 | grp == 3, vce(hc2)
display e(N)
lincom treat
