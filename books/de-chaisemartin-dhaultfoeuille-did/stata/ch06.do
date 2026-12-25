* de Chaisemartin and D'Haultfoeuille, the Wolfers (2006) application (ch06.do):
* unilateral divorce laws and divorce rates, a binary staggered design.
* The authors' Solutions/Wolfers 2006/solution.do, with every number exported.
clear all
do dd_setup.do
parity_open ch06

use "$dd/wolfers2006_didtextbook.dta", clear

*** 1) Static TWFE regression
reg div_rate udl i.state i.year [w=stpop], vce(cluster state)
pvars ex6_1_twfe udl

*** 2) Decomposing the static TWFE regression
twowayfeweights div_rate state year udl, type(feTR) test_random_weights(exposurelength) weight(stpop)
ptwfw ex6_2_weights

*** 3) Testing randomized treatment timing
reg div_rate i.early_late_never if cohort!=1956&year<=1968 [w=stpop], vce(cluster state)
pex ex6_3_timing

*** 4) Event-study TWFE regression
reg div_rate rel_time* i.state i.year [w=stpop], vce(cluster state)
pvars ex6_4_es rel_time1 rel_time2 rel_time3 rel_time4 rel_time5 rel_time6 rel_time7 rel_time8 ///
    rel_time9 rel_time10 rel_time11 rel_time12 rel_time13 rel_time14 rel_time15 rel_time16 ///
    rel_timeminus1 rel_timeminus2 rel_timeminus3 rel_timeminus4 rel_timeminus5 rel_timeminus6 ///
    rel_timeminus7 rel_timeminus8 rel_timeminus9
test rel_timeminus1 rel_timeminus2 rel_timeminus3 rel_timeminus4 rel_timeminus5 rel_timeminus6 rel_timeminus7 rel_timeminus8 rel_timeminus9
pnum ex6_4_pretest F r(F) p r(p)

*** 5) Decomposing the first estimated effect in the event-study TWFE regression
twowayfeweights div_rate state year rel_time1, type(feTR) test_random_weights(year) weight(stpop) other_treatments(rel_time2-rel_time16) controls(rel_timeminus1-rel_timeminus9)
ptwfw ex6_5_weights

*** 6) Sun and Abraham event-study estimators
preserve
replace cohort=. if cohort==0
replace rel_timeminus9=(year==cohort-1-9)
gen rel_timeminus10=(year==cohort-1-10)
gen rel_timeminus11=(year==cohort-1-11)
gen rel_timeminus12=(year==cohort-1-12)
gen rel_timeminus13=(year<=cohort-1-13)
drop rel_time14 rel_time15 rel_time16
replace rel_time13=(year>=cohort-1+13)
drop if cohort==1956
eventstudyinteract div_rate rel_time* [aweight=stpop], ///
    absorb(i.state i.year) cohort(cohort) control_cohort(controlgroup) ///
    vce(cluster state)
pbv ex6_6_sa e(b_iw) e(V_iw) , n(e(N))
restore

*** 7) Estimators of Callaway and Sant'Anna
preserve
csdid div_rate [weight=stpop], ivar(state) time(year) gvar(cohort) notyet agg(event)
pbv ex6_7_cs e(b) e(V)
restore
* Not in the book: the same with each state's 1968 population, a weight that is
* constant within state (StatsPAI requires one; see the chapter script)
preserve
csdid div_rate [weight=stpop1968], ivar(state) time(year) gvar(cohort) notyet agg(event)
pbv ex6_7_cs_1968 e(b) e(V)
restore

*** 8) Estimators of de Chaisemartin and D'Haultfoeuille
* (the command stores its intermediate variables in the default type; as floats
* they move the joint p-value, 6.7e-12, in the fourth digit)
set type double
did_multiplegt_dyn div_rate state year udl, effects(13) placebo(13) weight(stpop) graph_off
set type float
pbv ex6_8_dcdh e(b) e(V)
pnum ex6_8_tests p_joint_effects e(p_jointeffects) p_joint_placebo e(p_jointplacebo)
* Condition number of the variance of the placebos
matrix symeigen X v=didmgt_Var_Placebo
pnum ex6_8_condition cond v[1,1]/v[1,13]
* sup-t test (critical value simulated by sotable: 1,000,000 normal draws). sotable
* 15.0.1 stops with r(198) in Stata 18 after computing the results, when it
* displays them; sotable18 is the same program without the Stata 19 options.
set seed 1
sotable18, pnames(Placebo_1 Placebo_2 Placebo_3 Placebo_4 Placebo_5 Placebo_6 Placebo_7 Placebo_8 Placebo_9 Placebo_10 Placebo_11 Placebo_12 Placebo_13) normal
psc ex6_8_supt_p r(p)
psc ex6_8_supt_crit r(c)

*** 9) Estimators of Borusyak et al.
preserve
replace cohort=. if cohort==0
did_imputation div_rate state year cohort [aweight=stpop], horizons(0/12) autosample minn(0) pre(13)
pbv ex6_9_bjs e(b) e(V) , n(e(N))
pnum ex6_9_pretest F e(pre_F) p e(pre_p)
restore

parity_close
