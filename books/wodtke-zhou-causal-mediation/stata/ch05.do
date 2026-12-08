* Wodtke and Zhou, Causal Mediation Analysis, Chapter 5 (path-specific
* effects). Reference run for ch05_path_specific_effects.py; the authors'
* programs are the .do files under original/code/ch5. reps(2): the point
* estimates do not depend on cmed's bootstrap.
clear all
do cma_setup.do
parity_open ch05
global D att22
global M1 ever_unemp_age3539
global M2 log_faminc_adj_age3539
global Y std_cesd_age40

* ---- Table 5.1: one mediator at a time (two analytic samples) --------------
use "$data/nlsy79BK_ed2.dta", clear
preserve
dropmiss cesd_age40 att22 $M1 $C
egen std_cesd_age40 = std(cesd_age40)
cmed linear $Y $M1 $D = $C, nointer reps(2)
pb ex5_1_m1_nointer
cmed linear $Y $M1 $D = $C, reps(2)
pb ex5_1_m1_inter
restore
dropmiss cesd_age40 att22 $M2 $C
egen std_cesd_age40 = std(cesd_age40)
cmed linear $Y $M2 $D = $C, nointer reps(2)
pb ex5_1_m2_nointer
cmed linear $Y $M2 $D = $C, reps(2)
pb ex5_1_m2_inter

* ---- Tables 5.2, 5.5, 5.6: both mediators (NLSY79, N = 3,334) -------------
use "$data/nlsy79BK_ed2.dta", clear
dropmiss cesd_age40 att22 $M1 $M2 $C
egen std_cesd_age40 = std(cesd_age40)
cmed linear $Y ($M2 $M1) $D = $C, nointer reps(2)
pb ex5_2_joint_nointer
cmed linear $Y ($M2 $M1) $D = $C, reps(2)
pb ex5_2_joint_inter
cmed linear $Y ($M2 $M1) $D = $C, paths nointer reps(2)
pb ex5_5_paths_nointer
cmed linear $Y ($M2 $M1) $D = $C, paths reps(2)
pb ex5_5_paths_inter
* cmed's pure imputation (printed) and the R/text version (compared)
cmed impute ((regress) $Y) ($M2 $M1) $D = $C, paths nointer reps(2)
matrix list e(b)
rpathimp ex5_6_pathimp $Y $D "$M1 $M2" "$C"
cmed impute ((regress) $Y) ($M2 $M1) ((logit) $D) = $C, paths nointer reps(2)
pb ex5_6_pathimp_w

* ---- Tables 5.8-5.9 and Figure 5.6: Brader et al. (2008) -------------------
use "$data/Brader_et_al2008.dta", clear
dropmiss immigr emo p_harm tone_eth ppage ppeducat ppgender ppincimp
egen std_immigr = std(4-immigr)
qui tab ppeducat, gen(ppeducat_)
drop ppeducat_1
rename ppeducat_2 hs
rename ppeducat_3 sc
rename ppeducat_4 ba
qui tab ppgender, gen(ppgender_)
drop ppgender_1
rename ppgender_2 female
global CB ppage female hs sc ba ppincimp
cmed linear std_immigr (emo p_harm) tone_eth = $CB, paths nointer reps(2)
pb ex5_8_paths_nointer
cmed linear std_immigr (emo p_harm) tone_eth = $CB, paths reps(2)
pb ex5_8_paths_inter
cmed impute ((regress) std_immigr) (emo p_harm) tone_eth = $CB, paths nointer reps(2)
matrix list e(b)
rpathimp ex5_9_pathimp_nointer std_immigr tone_eth "p_harm emo" "$CB"
cmed impute ((regress) std_immigr) (emo p_harm) tone_eth = $CB, paths reps(2)
matrix list e(b)
rpathimp ex5_9_pathimp_inter std_immigr tone_eth "p_harm emo" "$CB" inter
* Figure 5.6: the calibration regressions of the sensitivity analysis
regress std_immigr tone_eth p_harm emo ppage female hs sc ba ppincimp
pex ex5_6_fig_uy
regress female tone_eth p_harm emo ppage hs sc ba ppincimp
pex ex5_6_fig_du_female
regress ba tone_eth p_harm emo ppage female hs sc ppincimp
pex ex5_6_fig_du_ba

parity_close
