* Regression and Other Stories, Chapter 8 -- Stata reference run.
do ros_setup.do
parity_open ch08
rosuse hibbs
regress vote growth
pnum sec8_1_hibbs_sigma sigma_hat e(rmse) sigma_ml sqrt(e(rss)/e(N)) loglik e(ll)
parity_close
