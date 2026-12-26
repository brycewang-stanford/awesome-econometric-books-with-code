* Chapter 14. Outcome Regression and Standardization
* https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html
* Run from the book's folder.
cd data/ch14

* --- A continuous outcome ---
use nhefs14, clear
regress wt82_71 i.qsmk##c.smokeintensity c.smokeintensity#c.smokeintensity ///
    i.sex i.race c.age##c.age i.education c.smokeyrs##c.smokeyrs ///
    i.exercise i.active c.wt71##c.wt71, vce(robust)
margins, dydx(qsmk)

teffects ra (wt82_71 i.sex i.race c.age##c.age i.education ///
    c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
    i.exercise i.active c.wt71##c.wt71) (qsmk)
teffects ra (wt82_71 i.sex i.race c.age##c.age i.education ///
    c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
    i.exercise i.active c.wt71##c.wt71) (qsmk), atet

* --- A binary outcome ---
logit death i.qsmk i.sex i.race c.age##c.age i.education ///
    smokeintensity smokeyrs i.exercise i.active wt71
margins qsmk
margins, dydx(qsmk)

* --- Against the experimental benchmark: the NSW experiment and a known-truth simulation ---
use nsw14, clear
teffects ra (re78 age educ black hisp married nodegree re74 re75) (treat), atet
