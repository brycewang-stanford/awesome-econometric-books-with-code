* Regression and Other Stories, Chapter 9 -- Stata reference run.
do ros_setup.do
parity_open ch09
rosuse hibbs
regress vote growth
local s = e(rmse)
lincom _cons + 2*growth
pnum sec9_1_hibbs_predict linpred r(estimate) se_linpred r(se) sd_predict sqrt(r(se)^2+`s'^2)
clear
input double x double y
-2 50
-1 44
0 50
1 47
2 56
end
regress y x
pex sec9_2_sexratio_lm
bayes, prior({y:_cons}, normal(48.8, 0.25)) prior({y:x}, normal(0, 0.04)) ///
    prior({sigma2}, igamma(0.01, 0.01)) mcmcsize(100000) burnin(5000) rseed(9) dots(0): regress y x
pmcmc sec9_3_sexratio_bayes
parity_close
