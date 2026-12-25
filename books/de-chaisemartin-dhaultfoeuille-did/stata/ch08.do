* de Chaisemartin and D'Haultfoeuille, Chapter 8 with Gentzkow, Shapiro and
* Sinkinson (2011): heterogeneity-robust estimators for a general design
* (non-binary treatment that can change several times).
* The authors' Solutions/Gentzkow et al 2011/solution.do, "Chapter 8", with
* every number exported.
clear all
do dd_setup.do
parity_open ch08

use "$dd/gentzkowetal_didtextbook.dta", clear

*** 1. Distributed lag TWFE Regression
areg prestout i.year numdailies lag_numdailies, absorb(cnty90) cluster(cnty90)
pvars ex8_1_dl numdailies lag_numdailies
twowayfeweights prestout cnty90 year numdailies, other_treatments(lag_numdailies) type(feTR)
ptwfw ex8_1_weights_current
twowayfeweights prestout cnty90 year lag_numdailies, other_treatments(numdailies) type(feTR)
ptwfw ex8_1_weights_lag

*** 2. Non-normalized event-study effects
did_multiplegt_dyn prestout cnty90 year numdailies, effects(4) placebo(4) effects_equal(all) graph_off
pbv ex8_2_dcdh e(b) e(V)
pnum ex8_2_tests p_joint_placebo e(p_jointplacebo) p_equal_effects e(p_equality_effects)
* Switchers' counterfactual outcome without a treatment change
gen ytilde=-prestout*(year<first_change)
did_multiplegt_dyn ytilde cnty90 year numdailies, effects(4) graph_off
pbv ex8_2_ytilde e(b) e(V)

*** 3. Paths whose effect is averaged, and path-specific effects
did_multiplegt_dyn prestout cnty90 year numdailies, effects(2) by_path(3) graph_off
* e() keeps the last path displayed, (0, 1, 2): its two effects and the average total effect
pbv ex8_3_path_012 e(b) e(V)
pnum ex8_3_path_012_n switchers1 e(N_switchers_effect_1) switchers2 e(N_switchers_effect_2)

*** 4. Normalized event-study effects
did_multiplegt_dyn prestout cnty90 year numdailies, effects(4) placebo(4) normalized normalized_weights effects_equal(all) graph_off
pbv ex8_4_normalized e(b) e(V)
pnum ex8_4_tests p_joint_placebo e(p_jointplacebo) p_equal_effects e(p_equality_effects)

*** 5. Testing if the lagged number of newspapers affects turnout
did_multiplegt_dyn prestout cnty90 year numdailies if year<first_change|same_treat_after_first_change==1, effects(2) effects_equal(all) same_switchers graph_off
pbv ex8_5_same e(b) e(V)
pnum ex8_5_tests p_equal_effects e(p_equality_effects)

*** 6. Estimators assuming away effects of lagged treatments on the outcome
did_multiplegt_stat prestout cnty90 year numdailies, placebo(1) exact_match
pbv ex8_6_stat e(b) e(V)
tab lag_numdailies if year==first_change, matcell(F) matrow(R)
forvalues i = 1/`=rowsof(F)' {
    pnum ex8_6_tab_first n`=R[`i',1]' F[`i',1]
}
tab lag_numdailies if changedailies!=0&changedailies!=.&year!=1868, matcell(F) matrow(R)
forvalues i = 1/`=rowsof(F)' {
    pnum ex8_6_tab_changes n`=R[`i',1]' F[`i',1]
}

**************** Binarizing and staggerizing
gen bin_stag=(year>=first_change)
gen bin_stag_fd=(year==first_change)
areg prestout i.year bin_stag, absorb(cnty90) cluster(cnty90)
pvars ex8_7_bin_twfe bin_stag
twowayfeweights prestout cnty90 year bin_stag, type(feTR)
ptwfw ex8_7_bin_weights
areg changeprestout bin_stag_fd, absorb(year) cluster(cnty90)
pvars ex8_7_bin_fd bin_stag_fd
did_multiplegt_stat prestout cnty90 year bin_stag, placebo(1) exact_match
pbv ex8_7_bin_stat e(b) e(V)

**************** The stayers' means by previous treatment (added row)
* ex8_6_stat above is the book's command. Its polynomial is meant to fit the
* stayers' mean at every previous treatment exactly, but regress omits nearly
* collinear powers and rounding decides which: with the counties renumbered at
* random the AS is .005937 or .006028 instead of .006061. With one dummy per
* previous treatment the numbering plays no part.
do dmstat_cells.do
did_multiplegt_stat prestout cnty90 year numdailies, placebo(1) exact_match
pbv ex8_6_stat_cells e(b) e(V)

parity_close
