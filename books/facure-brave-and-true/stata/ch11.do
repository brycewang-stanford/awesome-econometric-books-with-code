* Facure, Chapter 11 -- Propensity Score (ch11.do).
* Reads the simulated schools written by ch11_propensity_score.py.
clear all
do fb_setup.do
parity_open ch11

fbcsv learning_mindset.csv
regress achievement_score intervention
pex ex11_1

local cont success_expect frst_in_family school_mindset school_achievement ///
    school_ethnic_minority school_poverty school_size
logit intervention i.ethnicity i.gender i.school_urbanicity `cont'
pex ex11_2
predict double propensity_score, pr

* Horvitz-Thompson: weighted sums over n
gen double w = cond(intervention == 1, 1/propensity_score, 1/(1 - propensity_score))
quietly summarize w if intervention == 1
local sw1 = r(sum)
quietly summarize w if intervention == 0
local sw0 = r(sum)
gen double yw = achievement_score*w
quietly summarize yw if intervention == 1
local y1 = r(sum)/_N
quietly summarize yw if intervention == 0
local y0 = r(sum)/_N
gen double ht = (intervention - propensity_score)/(propensity_score*(1 - propensity_score))*achievement_score
quietly summarize ht
pnum ex11_3 sum_w_treated `sw1' sum_w_untreated `sw0' y1 `y1' y0 `y0' ate r(mean)

teffects ipw (achievement_score) (intervention i.ethnicity i.gender i.school_urbanicity `cont', logit), ate
pex ex11_4

regress achievement_score intervention propensity_score
pex ex11_6
teffects nnmatch (achievement_score propensity_score) (intervention), ate nneighbor(1) ///
    biasadj(propensity_score)
pex ex11_7

fbcsv ch11_schools.csv sim
logit T school
predict double ps, pr
gen double htw = (T - ps)/(ps*(1 - ps))*y
quietly summarize htw
local with = r(mean)
quietly summarize T
local ps0 = r(mean)
gen double htwo = (T - `ps0')/(`ps0'*(1 - `ps0'))*y
quietly summarize htwo
pnum ex11_5 ate_with_school `with' ate_without_school r(mean)

parity_close
