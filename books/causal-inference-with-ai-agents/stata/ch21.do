* Chapter 21. Regression Discontinuity
* https://brycewang-stanford.github.io/statspai-book/chapters/21-regression-discontinuity.html
* Run from the book's folder.
cd data/ch21

* --- In StatsPAI, Stata and R: sp.rdrobust; rdrobust ---
use senate21, clear
rdrobust y x, c(0) all

* --- The picture: sp.rdplot ---
rdplot y x, c(0) hide

* --- The window as an experiment ---
rdrandinf y x, cutoff(0) wl(-0.75) wr(0.75) reps(10000) seed(21)

* --- The density test is a balance test on the count ---
rddensity x, c(0)
