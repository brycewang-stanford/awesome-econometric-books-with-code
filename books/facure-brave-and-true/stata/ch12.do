* Facure, Chapter 12 -- Doubly Robust Estimation (ch12.do).
* Reads the wrong models drawn by ch12_doubly_robust_estimation.py.
clear all
do fb_setup.do
parity_open ch12

fbcsv learning_mindset.csv
local x success_expect frst_in_family school_mindset school_achievement ///
    school_ethnic_minority school_poverty school_size i.ethnicity i.gender i.school_urbanicity
teffects aipw (achievement_score `x') (intervention `x', logit), ate
pex ex12_1

* the same formula with a wrong propensity score, and with wrong outcome models
gen long row = _n
tempfile main
save `main'
fbcsv ch12_wrong_models.csv sim
gen long row = _n
merge 1:1 row using `main', nogenerate
regress achievement_score `x' if intervention == 0
predict double m0
regress achievement_score `x' if intervention == 1
predict double m1
logit intervention `x'
predict double ps, pr
gen double a1 = intervention*(achievement_score - m1)/ps_wrong + m1
gen double a0 = (1 - intervention)*(achievement_score - m0)/(1 - ps_wrong) + m0
gen double b1 = intervention*(achievement_score - mu1)/ps + mu1
gen double b0 = (1 - intervention)*(achievement_score - mu0)/(1 - ps) + mu0
foreach v in a1 a0 b1 b0 {
    quietly summarize `v'
    local `v' = r(mean)
}
pnum ex12_2 ate_wrong_ps (`a1')-(`a0') ate_wrong_mu (`b1')-(`b0')

parity_close
