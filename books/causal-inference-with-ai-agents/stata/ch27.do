* Chapter 27. Causal Survival Analysis
* https://brycewang-stanford.github.io/statspai-book/chapters/27-survival.html
* Run from the book's folder.
cd data/ch27

* --- Curves and the log-rank test ---
use nhefs27, clear
stset survtime, failure(death)
sts list, by(qsmk) at(60 120)
sts test qsmk

* --- Adjusted survival curves ---
preserve
expand survtime
bysort seqn: generate time = _n - 1
generate event = (time == survtime - 1 & death == 1)
generate timesq = time^2
logit event i.qsmk i.qsmk#c.time i.qsmk#c.timesq c.time c.timesq ///
    [pweight = sw], cluster(seqn) nolog

* one grid of 120 months for each arm, then multiply
keep if seqn == seqn[1]
expand 2, generate(arm)
replace qsmk = arm
predict h, pr
bysort arm (time): generate surv = exp(sum(ln(1 - h)))
list arm time surv if inlist(time, 59, 119), noobs sep(2)

restore
stteffects ra (sex race age smokeintensity smokeyrs wt71, weibull) (qsmk)

* --- Restricted mean survival time ---
stci, rmean by(qsmk)

* --- The Cox model ---
stcox qsmk, efron
stcox qsmk sex race age smokeintensity smokeyrs wt71, efron
stset survtime [pweight = sw], failure(death)
stcox qsmk

* --- Competing events ---
use cr27, clear
stset month, failure(cause == 1)
stcox drug, efron
stcrreg drug, compete(cause == 2)
