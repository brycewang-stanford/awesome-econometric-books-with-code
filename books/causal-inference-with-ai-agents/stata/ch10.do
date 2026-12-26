* Chapter 10. The Target Trial
* https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html
* Run from the book's folder.
cd data/ch10

* --- The emulation ---
use nhefs10, clear
logit qsmk sex race age age_sq wt71 wt71_sq smokeintensity smokeintensity_sq ///
    smokeyrs smokeyrs_sq education_* exercise_* active_*
predict double ps, pr
summarize qsmk, meanonly
generate double sw = cond(qsmk == 1, r(mean) / ps, (1 - r(mean)) / (1 - ps))
summarize sw
regress wt82_71 qsmk [pweight = sw], vce(robust)

* --- Clone-censor-weight on the cohort ---
use long, clear
expand 2, generate(arm)
label define arm 0 "never start" 1 "start within 6 months"
label values arm arm

* a clone deviates when the patient's behaviour leaves the strategy
generate byte deviates = cond(arm == 0, on == 1, month >= 5 & on == 0)
bysort arm id (month): generate byte gone = sum(deviates) > deviates
drop if gone
generate byte stays = 1 - deviates

* probability of staying, by frailty; arm 1 can be censored only in month 5
generate double p_stay = 1
quietly logit stays i.frail if arm == 0
predict double p0 if arm == 0, pr
quietly logit stays i.frail if arm == 1 & month == 5
predict double p1 if arm == 1 & month == 5, pr
replace p_stay = p0 if arm == 0
replace p_stay = p1 if arm == 1 & month == 5
bysort arm id (month): generate double w = exp(sum(-ln(p_stay)))
drop if deviates

* monthly hazards and the 24-month risk, plain and weighted
generate double w_event = w * event
collapse (mean) h_plain = event (sum) w_event w, by(arm month)
generate double h_w = w_event / w
bysort arm (month): generate double risk_plain = 1 - exp(sum(ln(1 - h_plain)))
bysort arm (month): generate double risk_w = 1 - exp(sum(ln(1 - h_w)))
list arm risk_plain risk_w if month == 23, noobs

* --- In Stata and in R: splitting the follow-up ---
use cohort, clear
tabulate ever, summarize(died)

stset fu, failure(died) id(id)
stsplit post, at(0) after(time = start)
replace post = post + 1
replace post = 0 if missing(start)
strate post, per(100)
