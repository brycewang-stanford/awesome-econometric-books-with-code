* Facure, Causal Inference in Python, Chapter 5 -- Propensity Score (ch05.do).
* Reads the simulated data written by ch05_propensity_score.py.
clear all
do cip_setup.do
parity_open ch05

cipcsv management_training.csv
regress engagement_score intervention
pex ex5_1
* patsy puts the C() dummies first
regress engagement_score i.gender i.role intervention tenure last_engagement_score ///
    department_score n_of_reports
pex ex5_2
* tight tolerances: at the default ones the scores stop about 6e-9 short of the
* maximum, enough to change a few nearest neighbours in teffects nnmatch below
logit intervention i.n_of_reports i.gender i.role tenure last_engagement_score department_score, ///
    tol(1e-12) ltol(1e-14) nrtol(1e-14)
pex ex5_3
predict double propensity_score, pr
regress engagement_score intervention propensity_score
pex ex5_4
teffects nnmatch (engagement_score propensity_score) (intervention), ate nneighbor(1)
pex ex5_5

gen double w = cond(intervention == 1, 1/propensity_score, 1/(1 - propensity_score))
gen double yw = engagement_score*w
quietly summarize intervention
local pt = r(mean)
gen double ws = cond(intervention == 1, `pt'/propensity_score, (1-`pt')/(1 - propensity_score))
gen double yws = engagement_score*ws
quietly summarize w if intervention == 1
local sw1 = r(sum)
quietly summarize w if intervention == 0
local sw0 = r(sum)
quietly summarize ws if intervention == 1
local ss1 = r(sum)
quietly summarize ws if intervention == 0
local ss0 = r(sum)
quietly summarize yw if intervention == 1
local y1 = r(sum)/_N
quietly summarize yw if intervention == 0
local y0 = r(sum)/_N
quietly summarize yws if intervention == 1
local m1 = r(sum)/r(N)
quietly summarize yws if intervention == 0
local m0 = r(sum)/r(N)
pnum ex5_6 y1 `y1' y0 `y0' ate `y1'-`y0' sum_w_treated `sw1' sum_w_untreated `sw0' ///
    sum_ws_treated `ss1' sum_ws_untreated `ss0' ate_stable `m1'-`m0'

local x i.n_of_reports i.gender i.role tenure last_engagement_score department_score
teffects ipw (engagement_score) (intervention `x', logit), ate
pex ex5_7
teffects aipw (engagement_score `x') (intervention `x', logit), ate
pex ex5_9

program define htipw
    * htipw: Horvitz-Thompson IPW of y on t with a logit of t on x; r(ate)
    quietly logit t x
    tempvar ps h
    quietly predict double `ps', pr
    quietly gen double `h' = (t - `ps')/(`ps'*(1 - `ps'))*y
    quietly summarize `h'
end

cipcsv ch05_no_pos.csv sim
htipw
pnum ex5_8 ate r(mean)

foreach s in easy_t easy_y {
    cipcsv ch05_`s'.csv sim
    quietly regress y x if t == 0
    predict double m0
    quietly regress y x if t == 1
    predict double m1
    gen double d = m1 - m0
    quietly summarize d
    local reg = r(mean)
    gen double x3 = x^3
    quietly regress y i.t##(c.x c.x3)
    quietly margins r.t
    local cubic = r(b)[1,1]
    htipw
    local ipw = r(mean)
    teffects aipw (y x) (t x, logit), ate
    local dr = _b[ATE:r1vs0.t]
    if "`s'" == "easy_t" {
        pnum ex5_10 regression `reg' cubic `cubic' ipw `ipw' dr `dr'
        pex ex5_11
    }
    else {
        pnum ex5_12 regression `reg' cubic `cubic' ipw `ipw' dr `dr'
        pex ex5_13
    }
}

cipcsv interest_rate.csv
regress duration interest
pex ex5_14
regress interest ml_1 ml_2
pex ex5_15
predict double xb
predict double e, resid
quietly summarize e
local sde = r(sd)*sqrt((r(N)-1)/r(N))
gen double gps = normalden(interest, xb, `sde')
quietly summarize interest
gen double stab = normalden(interest, r(mean), r(sd)*sqrt((r(N)-1)/r(N)))
gen double w = 1/gps
gen double sw = stab/gps
regress duration interest [aweight = w]
pex ex5_16
regress duration interest [aweight = sw]
pex ex5_17
quietly summarize sw
pnum ex5_18 sum_stable_weights r(sum) gps1 gps[1] gps2 gps[2]

cipcsv ch05_key_ideas.csv sim
regress y t
pex ex5_19
quietly regress t x
predict double t_res, resid
predict double t_hat
quietly summarize t_res
local sdt = r(sd)*sqrt((r(N)-1)/r(N))
quietly summarize t
replace t_res = t_res + r(mean)
gen double stab = normalden(t, r(mean), r(sd)*sqrt((r(N)-1)/r(N)))
quietly regress y x
predict double y_res, resid
quietly summarize y
replace y_res = y_res + r(mean)
regress y_res t_res
pex ex5_20
gen double w = stab/normalden(t, t_hat, `sdt')
regress y t [aweight = w]
pex ex5_21

parity_close
