* Regression and Other Stories, Chapter 14 -- Stata reference run.
do ros_setup.do
parity_open ch14
rosuse wells
generate double log_arsenic = ln(arsenic)
foreach v in dist100 arsenic educ4 log_arsenic {
    quietly summarize `v'
    generate double c_`v' = `v' - r(mean)
}
logit switch dist100 arsenic c.dist100#c.arsenic
pex sec14_1_wells_inter
logit switch c_dist100 c_arsenic c.c_dist100#c.c_arsenic
pex sec14_2_wells_centred
logit switch dist100 arsenic educ4 assoc
pex sec14_3_wells_educ_assoc
logit switch dist100 arsenic educ4
pex sec14_4_wells_educ
logit switch c_dist100 c_arsenic c_educ4 c.c_dist100#c.c_educ4 c.c_arsenic#c.c_educ4
pex sec14_5_wells_educ_inter
logit switch dist100 log_arsenic
pex sec14_6_wells_log
logit switch dist100 log_arsenic c.dist100#c.log_arsenic
pex sec14_7_wells_log_inter
logit switch c_dist100 c_log_arsenic c_educ4 c.c_dist100#c.c_educ4 c.c_log_arsenic#c.c_educ4
pex sec14_8_wells_log_educ
parity_close
