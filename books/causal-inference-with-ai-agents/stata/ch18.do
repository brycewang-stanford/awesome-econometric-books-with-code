* Chapter 18. Heterogeneous Effects and Policy Learning
* https://brycewang-stanford.github.io/statspai-book/chapters/18-heterogeneous-effects.html
* Run from the book's folder.
cd data/ch18

* --- In Stata and R: interactions and margins ---
use thornton18, clear
regress got i.any##i.far, vce(hc2)
margins far, dydx(any)
