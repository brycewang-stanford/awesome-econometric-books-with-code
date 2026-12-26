* Chapter 12. Confounding, Selection Bias and Measurement Bias
* https://brycewang-stanford.github.io/statspai-book/chapters/12-bias.html
* Run from the book's folder.
cd data/ch12

* --- The selection model ---
use women12, clear
heckman lnwage course educ, select(employed = course educ kids) twostep
heckman lnwage course educ, select(employed = course educ kids)

* --- Measurement error ---
use trainees12, clear
regress earn reported
correlate reported reported2
eivreg earn reported, reliab(reported `=r(rho)')

* community command (Hardin, Schmiediche and Carroll 2003), not run:
* generate diff = reported - reported2
* summarize diff
* matrix suu = (r(Var) / 2)
* simex (earn=) (hours: reported), suuinit(suu) seed(12)
