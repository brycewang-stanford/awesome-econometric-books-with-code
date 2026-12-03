* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 13 -- experiments and quasi-experiments (ch13.do). The simulated
* data are the ones ch13_experiments.py writes to $hk/sim (run it first).
clear all
do hk_setup.do
parity_open ch13

* 13.3 the STAR experiment: the class type as dummies (regular is the base)
import delimited "$hk/STAR.csv", asdouble clear
foreach g in k 1 2 3 {
    gen double score`g' = read`g' + math`g'
    gen double small`g' = cond(star`g' == "", ., star`g' == "small")
    gen double aide`g' = cond(star`g' == "", ., star`g' == "regular+aide")
    regress score`g' small`g' aide`g', vce(robust)
    pex sec13_3_fm`g'
    scalar b_s = _b[small`g']
    scalar se_s = _se[small`g']
    scalar b_a = _b[aide`g']
    scalar se_a = _se[aide`g']
    quietly summarize score`g'
    scalar ssd = r(sd)
    pnum sec13_3_sd_`g' Small scalar(b_s)/scalar(ssd) SmallSE scalar(se_s)/scalar(ssd) RegAide scalar(b_a)/scalar(ssd) RegAideSE scalar(se_a)/scalar(ssd) SSD scalar(ssd)
}

* kindergarten with teacher experience, school effects and student
* characteristics (R's NA stays missing)
gen double black = cond(ethnicity == "", ., ethnicity == "afam")
gen double race = cond(ethnicity == "", ., inlist(ethnicity, "afam", "cauc"))
gen double boy = cond(gender == "", ., gender == "male")
gen double free = cond(lunchk == "", ., lunchk == "free")
regress scorek smallk aidek experiencek, vce(robust)
pex sec13_3_K1
regress scorek i.schoolidk smallk aidek experiencek, vce(robust)
pex sec13_3_K2
regress scorek i.schoolidk smallk aidek experiencek boy free black race, vce(robust)
pex sec13_3_K3

* 13.4 differences-in-differences on the simulated data
import delimited "$hk/sim/ch13_did.csv", asdouble case(preserve) clear
quietly summarize y_post if TDummy == 1
scalar dd = r(mean)
quietly summarize y_pre if TDummy == 1
scalar dd = dd - r(mean)
quietly summarize y_post if TDummy == 0
scalar dd = dd - r(mean)
quietly summarize y_pre if TDummy == 0
scalar dd = dd + r(mean)
psc sec13_4_did_hand scalar(dd)
gen double dy = y_post - y_pre
regress dy TDummy
pex sec13_4_did_diff
gen long id = _n
rename (y_pre y_post) (Y0 Y1)
reshape long Y, i(id) j(Period2)
rename TDummy Treatment
regress Y c.Treatment##c.Period2
pex sec13_4_did_inter

* regression discontinuity: sharp (OLS on the threshold dummy and W) and
* the book's fuzzy design (2SLS of Y on the treatment probability,
* instrumented by the dummy). The treatment probability is 0.8 times the
* dummy, so the first stage fits exactly: ivregress refuses (r(481), the
* instrument is collinear with the endogenous regressor), and 2SLS is the
* OLS regression of Y on the probability and W.
import delimited "$hk/sim/ch13_sharp.csv", asdouble case(preserve) clear
regress y D W
pex sec13_4_sharp
import delimited "$hk/sim/ch13_fuzzy.csv", asdouble case(preserve) clear
regress Y treatProb W
pex sec13_4_fuzzy
regress Y D W
pex sec13_4_fuzzy_sharp

parity_close
