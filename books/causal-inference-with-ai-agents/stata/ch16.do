* Chapter 16. Doubly Robust Estimation: AIPW and TMLE
* https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html
* Run from the book's folder.
cd data/ch16

* --- sp.aipw and teffects aipw ---
use nhefs16, clear
teffects aipw (wt82_71 i.sex i.race c.age##c.age i.education ///
        c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
        i.exercise i.active c.wt71##c.wt71) ///
    (qsmk i.sex i.race c.age##c.age i.education ///
        c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
        i.exercise i.active c.wt71##c.wt71)

* --- teffects ipwra: the other doubly robust estimator ---
teffects ipwra (wt82_71 i.sex i.race c.age##c.age i.education ///
        c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
        i.exercise i.active c.wt71##c.wt71) ///
    (qsmk i.sex i.race c.age##c.age i.education ///
        c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
        i.exercise i.active c.wt71##c.wt71)

* --- sp.tmle and eltmle ---
use nhefs16, clear
generate age2 = age^2
generate wt71_2 = wt71^2
generate si2 = smokeintensity^2
generate sy2 = smokeyrs^2
eltmle wt82_71 qsmk sex race age age2 education smokeintensity si2 ///
    smokeyrs sy2 exercise active wt71 wt71_2, tmle

* --- Against the experimental benchmark: four estimators against the NSW experiment ---
use nsw16, clear
* Stata declines here too: r(322), as the book explains
capture noisily teffects ipwra (re78 age educ black hisp married nodegree re74 re75) ///
    (treat age educ black hisp married nodegree re74 re75), atet
