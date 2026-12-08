* Regression and Other Stories, Chapter 7 -- Stata reference run.
do ros_setup.do
parity_open ch07
rosuse hibbs
regress vote growth
pex sec7_1_hibbs
bayes, prior({vote:growth _cons}, normal(0, 10000)) prior({sigma2}, igamma(0.01, 0.01)) ///
    mcmcsize(100000) burnin(5000) rseed(7) dots(0): regress vote growth
pmcmc sec7_2_hibbs_bayes
parity_close
