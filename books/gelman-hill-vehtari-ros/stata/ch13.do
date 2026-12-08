* Regression and Other Stories, Chapter 13 -- Stata reference run.
do ros_setup.do
parity_open ch13
rosuse nes
keep if year == 1992 & !missing(rvote) & !missing(dvote) & (rvote == 1 | dvote == 1)
logit rvote income
pex sec13_1_nes92
rosuse wells
logit switch dist
pex sec13_2_wells_dist
logit switch dist100
pex sec13_3_wells_dist100
logit switch dist100 arsenic
pex sec13_4_wells_arsenic
bayes, prior({switch:dist100 arsenic _cons}, normal(0, 100)) ///
    mcmcsize(50000) burnin(5000) rseed(13) dots(0): logit switch dist100 arsenic
pmcmc sec13_5_wells_bayes
parity_close
