* Regression and Other Stories, Chapter 12 -- Stata reference run.
do ros_setup.do
parity_open ch12
rosuse kidiq
foreach v in mom_hs mom_iq {
    quietly summarize `v'
    generate double c_`v' = `v' - r(mean)
    generate double z_`v' = (`v' - r(mean)) / (2 * r(sd))
}
generate double c2_mom_hs = mom_hs - 0.5
generate double c2_mom_iq = mom_iq - 100
regress kid_score c_mom_hs c_mom_iq c.c_mom_hs#c.c_mom_iq
pex sec12_1_kid_centred
regress kid_score c2_mom_hs c2_mom_iq c.c2_mom_hs#c.c2_mom_iq
pex sec12_2_kid_recentred
regress kid_score z_mom_hs z_mom_iq c.z_mom_hs#c.z_mom_iq
pex sec12_3_kid_z
rosuse earnings
keep if earn > 0
generate double log_earn = ln(earn)
generate double log_height = ln(height)
regress log_earn height
pex sec12_4_logearn_height
regress log_earn height male
pex sec12_5_logearn_male
regress log_earn log_height male
pex sec12_6_loglog
regress log_earn height male c.height#c.male
pex sec12_7_logearn_inter
rosuse mesquite
encode group, generate(grp)
generate double canopy_volume = diam1 * diam2 * canopy_height
generate double canopy_area = diam1 * diam2
generate double canopy_shape = diam1 / diam2
foreach v in weight diam1 diam2 canopy_height total_height density canopy_volume canopy_area canopy_shape {
    generate double log_`v' = ln(`v')
}
regress weight i.grp diam1 diam2 canopy_height total_height density
pex sec12_8_mesquite_raw
regress log_weight i.grp log_diam1 log_diam2 log_canopy_height log_total_height log_density
pex sec12_9_mesquite_log
regress log_weight log_canopy_volume
pex sec12_10_mesquite_volume
regress log_weight i.grp log_canopy_volume log_canopy_area log_canopy_shape log_total_height log_density
pex sec12_11_mesquite_shape
parity_close
