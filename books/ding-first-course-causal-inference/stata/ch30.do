* Ding, Appendix A1 (chapter 30 here) -- Stata reference run.
clear all
do dn_setup.do
parity_open ch30
mata: Y = dn_draws("ch30_y", 500, 100); v = J(500, 1, .)
mata: for (m = 1; m <= 500; m++) v[m] = variance(Y[m, .]') / 100
mata: st_numscalar("mu", mean(mean(Y')')); st_numscalar("vh", mean(v))
pnum sec30_1_bootstrap mean scalar(mu) var_hat scalar(vh)
parity_close
