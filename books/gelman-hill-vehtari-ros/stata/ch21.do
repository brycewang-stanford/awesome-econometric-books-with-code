* Regression and Other Stories, Chapter 21 -- Stata reference run.
do ros_setup.do
parity_open ch21
rosuse sesame
regress watched encouraged
pex sec21_1_itt_watched
local zt = _b[encouraged]
regress postlet encouraged
pex sec21_2_itt_postlet
pnum sec21_3_wald wald _b[encouraged]/`zt'
ivregress 2sls postlet (watched = encouraged), small
pex sec21_4_iv
ivregress 2sls postlet i.site prelet setting (watched = encouraged), small
pex sec21_5_iv_covariates
rosuse chile
foreach v in read88 math88 {
    quietly summarize `v'
    generate double z_`v' = (`v' - r(mean)) / r(sd)
}
generate double diff_read92 = read92 - read88
regress read92 eligible rule2
pex sec21_6_chile_all
regress read92 eligible rule2 if abs(rule2) < 5
pex sec21_7_chile_near
regress read92 eligible rule2 c.eligible#c.rule2 if abs(rule2) < 5
pex sec21_8_chile_near_inter
regress read92 eligible rule2 read88 math88
pex sec21_9_chile_pretest_all
regress read92 eligible rule2 read88 math88 if abs(rule2) < 5
pex sec21_10_chile_pretest_near
regress read92 eligible rule2 z_read88 z_math88 c.eligible#c.z_read88
pex sec21_11_chile_z_inter
ivregress 2sls diff_read92 (p90 = eligible) if abs(rule2) < 5, small
pex sec21_12_chile_iv
parity_close
