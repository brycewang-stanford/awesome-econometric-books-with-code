* Regression and Other Stories, Chapter 15 -- Stata reference run.
do ros_setup.do
parity_open ch15
rosuse roaches
generate double roach100 = roach1 / 100
nbreg y roach100 treatment senior, exposure(exposure2)
pex sec15_1_roaches_nb
file write pfile "sec15_1_roaches_nb_disp,log_alpha," %21.0g (_b[/lnalpha]) "," %21.0g (_se[/lnalpha]) _n
file write pfile "sec15_1_roaches_nb_disp,ll," %21.0g (e(ll)) ",0" _n
poisson y roach100 treatment senior, exposure(exposure2)
pex sec15_2_roaches_pois
bayes, prior({y:roach100 treatment senior _cons}, normal(0, 100)) ///
    mcmcsize(50000) burnin(5000) rseed(15) dots(0): poisson y roach100 treatment senior, exposure(exposure2)
pmcmc sec15_3_roaches_pois_bayes
rosuse storable2
keep if person == 401
ologit vote value
pall sec15_4_storable_401
rosuse earnings
generate byte earn_pos = earn > 0
logit earn_pos height male
pex sec15_5_earn_positive
parity_close
