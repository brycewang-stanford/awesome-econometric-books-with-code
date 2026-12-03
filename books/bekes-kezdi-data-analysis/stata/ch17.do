* Békés and Kézdi, Chapter 17 -- probability prediction and classification (ch17.do).
* Written for this port: the authors' code is R only (ch17-predicting-firm-exit.R).
* Logit X1-X5, cross-validation on the folds of bk_sim.py, the holdout set;
* no LASSO, tree or random forest. logit, asis keeps the perfect predictors
* (as R's glm does).
clear all
set matsize 2000
do bk_setup.do
parity_open ch17

mata:
// pROC's coords(roc, "best", best.method="youden", best.weights=c(cost, prev)):
// thresholds at the midpoints of adjacent distinct predictions; the ones
// that maximize sens + r*spec, r = (1-prev)/(cost*prev). Returns rows
// (threshold, fp, fn), all ties.
real matrix bk_bestthr(real colvector y, real colvector p, real scalar prev, real scalar cost)
{
    real colvector u, cuts, score
    real scalar i, r, npos, nneg, best
    real matrix out
    u = uniqrows(p)
    cuts = (-.\ (u[|1\rows(u)-1|] + u[|2\rows(u)|]) :/ 2 \ .)
    cuts[1] = -1e300
    cuts[rows(cuts)] = 1e300
    npos = sum(y:==1)
    nneg = sum(y:==0)
    r = (1-prev)/(cost*prev)
    score = J(rows(cuts), 1, .)
    for (i=1; i<=rows(cuts); i++) {
        score[i] = sum((p:>=cuts[i]) :& (y:==1))/npos + r*sum((p:<cuts[i]) :& (y:==0))/nneg
    }
    best = max(score)
    out = J(0, 3, .)
    for (i=1; i<=rows(cuts); i++) {
        if (abs(score[i]-best) <= 1e-12) {
            out = out \ (cuts[i], sum((p:>=cuts[i]) :& (y:==0)), sum((p:<cuts[i]) :& (y:==1)))
        }
    }
    return(out)
}
end

import delimited using "$bk/bisnode_firms_clean.csv", clear asdouble
encode m_region_loc, generate(m_region_loc_f)
drop m_region_loc
rename m_region_loc_f m_region_loc
foreach v in default sales_mil sales_mil_log age profit_loss_year_pl {
    quietly summarize `v'
    pnum ex17_1_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}

local qualityvars balsheet_flag balsheet_length balsheet_notfullyear
local engvar total_assets_bs fixed_assets_bs liq_assets_bs curr_assets_bs share_eq_bs subscribed_cap_bs intang_assets_bs extra_exp_pl extra_inc_pl extra_profit_loss_pl inc_bef_tax_pl inventories_pl material_exp_pl profit_loss_year_pl personnel_exp_pl
local engvar2 extra_profit_loss_pl_quad inc_bef_tax_pl_quad profit_loss_year_pl_quad share_eq_bs_quad
local engvar3 extra_profit_loss_pl_flag_low inc_bef_tax_pl_flag_low profit_loss_year_pl_flag_low share_eq_bs_flag_low extra_exp_pl_flag_high extra_inc_pl_flag_high inventories_pl_flag_high material_exp_pl_flag_high personnel_exp_pl_flag_high curr_liab_bs_flag_high liq_assets_bs_flag_high subscribed_cap_bs_flag_high extra_profit_loss_pl_flag_high inc_bef_tax_pl_flag_high profit_loss_year_pl_flag_high share_eq_bs_flag_high extra_exp_pl_flag_error extra_inc_pl_flag_error inventories_pl_flag_error material_exp_pl_flag_error personnel_exp_pl_flag_error curr_liab_bs_flag_error liq_assets_bs_flag_error subscribed_cap_bs_flag_error extra_profit_loss_pl_flag_zero inc_bef_tax_pl_flag_zero profit_loss_year_pl_flag_zero share_eq_bs_flag_zero
local d1 d1_sales_mil_log_mod d1_sales_mil_log_mod_sq flag_low_d1_sales_mil_log flag_high_d1_sales_mil_log
local hr female ceo_age flag_high_ceo_age flag_low_ceo_age flag_miss_ceo_age ceo_count labor_avg_mod flag_miss_labor_avg foreign_management
local firm age age2 new i.ind2_cat i.m_region_loc i.urban_m
local inter1 i.ind2_cat##c.age i.ind2_cat##c.age2 i.ind2_cat##c.d1_sales_mil_log_mod i.ind2_cat##c.sales_mil_log i.ind2_cat##c.ceo_age i.ind2_cat##c.foreign_management i.ind2_cat##c.female i.ind2_cat##i.urban_m i.ind2_cat##c.labor_avg_mod
local inter2 c.sales_mil_log#c.age c.sales_mil_log#c.female c.sales_mil_log#c.profit_loss_year_pl c.sales_mil_log#c.foreign_management
local X2num sales_mil_log sales_mil_log_sq d1_sales_mil_log_mod profit_loss_year_pl fixed_assets_bs share_eq_bs curr_liab_bs curr_liab_bs_flag_high curr_liab_bs_flag_error age foreign_management
local X1 sales_mil_log sales_mil_log_sq d1_sales_mil_log_mod profit_loss_year_pl i.ind2_cat
local X2 `X2num' i.ind2_cat
local X3 sales_mil_log sales_mil_log_sq `firm' `engvar' `d1'
local X4 sales_mil_log sales_mil_log_sq `firm' `engvar' `engvar2' `engvar3' `d1' `hr' `qualityvars'
local X5 `X4' `inter1' `inter2'

* ---- full sample
regress default `X1'
pex ex17_2_ols_x1
logit default `X1', asis
pex ex17_2_logit_x1
logit default `X2', asis
pex ex17_2_logit_x2
margins, dydx(`X2num') post
pex ex17_2_logit_x2_me
regress default `X4'
pex ex17_2_ols_x4
* without asis: the flags that predict exit perfectly (an infinite
* coefficient) are dropped with the firms they predict
logit default `X4'
pex ex17_2_logit_x4

* ---- training and holdout sets, folds (draws of bk_sim.py)
preserve
import delimited using "$bk/sim/ch17_firms.csv", clear asdouble
tempfile u
save `u'
restore
merge 1:1 comp_id using `u', keep(master match) nogen
sort u_split
generate train = _n <= floor(0.8*_N)
quietly summarize default if train==1
local prev = r(mean)
local ntr = r(N)
quietly summarize default if train==0
pnum ex17_3_split n_train `ntr' n_holdout r(N) default_train `prev' default_holdout r(mean)
gsort -train u_fold
generate fold = 0 if train==1
forvalues i=1/5 {
    replace fold = `i' if fold==0 & _n <= (`i'/5)*`ntr'
}

forvalues m=1/5 {
    local srmse = 0
    local sauc = 0
    mata: thr = J(0, 3, .)
    mata: nk = J(0, 1, .)
    forvalues k=1/5 {
        quietly logit default `X`m'' if train==1 & fold!=`k', asis
        quietly predict p if train==1 & fold==`k', pr
        quietly generate e2 = (p-default)^2
        quietly summarize e2
        local srmse = `srmse' + sqrt(r(mean))
        quietly roctab default p
        local sauc = `sauc' + r(area)
        quietly count if train==1 & fold==`k'
        local nk = r(N)
        * (a missing value is not zero: select with a 0/1 marker)
        quietly generate byte touse = p<.
        mata: y = st_data(., "default", "touse"); pp = st_data(., "p", "touse"); b = bk_bestthr(y, pp, `prev', 10); thr = thr \ b; nk = nk \ J(rows(b), 1, `nk')
        drop p e2 touse
    }
    mata: st_numscalar("thr", mean(thr[., 1])); st_numscalar("loss", mean((thr[., 2] :* 1 + thr[., 3] :* 10) :/ nk))
    pnum ex17_3_cv rmse_X`m' `srmse'/5 auc_X`m' `sauc'/5 threshold_X`m' scalar(thr) loss_X`m' scalar(loss)
    if `m'==4 local topt = scalar(thr)
}

* ---- holdout: X4 on the training set
quietly logit default `X4' if train==1, asis
predict p if train==0, pr
generate e2 = (p-default)^2
quietly summarize e2
local rmse = sqrt(r(mean))
quietly roctab default p
local auc = r(area)
quietly summarize p
local pmean = r(mean)
pnum ex17_4_holdout rmse `rmse' auc `auc' mean_p `pmean'
foreach t in 50 mean opt {
    if "`t'"=="50" local thr = 0.5
    if "`t'"=="mean" local thr = `pmean'
    if "`t'"=="opt" local thr = `topt'
    quietly count if train==0 & p<`thr' & default==0
    local tn = r(N)
    quietly count if train==0 & p<`thr' & default==1
    local fn = r(N)
    quietly count if train==0 & p>=`thr' & default==0
    local fp = r(N)
    quietly count if train==0 & p>=`thr' & default==1
    pnum ex17_4_holdout t`t'_tn `tn' t`t'_fn `fn' t`t'_fp `fp' t`t'_tp r(N)
}
quietly count if train==0
pnum ex17_4_holdout loss_topt (`fp'*1+`fn'*10)/r(N)
quietly count if train==0 & default==1
local npos = r(N)
quietly count if train==0 & default==0
local nneg = r(N)
forvalues j=1/15 {
    quietly count if train==0 & p>=`j'/20 & default==1
    local tpr = r(N)/`npos'
    quietly count if train==0 & p>=`j'/20 & default==0
    pnum ex17_4_roc tpr_`j' `tpr' fpr_`j' r(N)/`nneg'
}

parity_close
