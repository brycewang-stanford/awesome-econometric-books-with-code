clear all
set scheme stsj


use fertil2
quietly regress ceb age agefbrth contracept
estimates store nonRobust
summarize ceb age agefbrth contracept children if e(sample)

label variable age "Age"
label variable agefbrth "Age at first birth"
label variable contracept "Use of contraceptives"
regress ceb age agefbrth contracept, vce(robust)
estimates store Robust
quietly regress ceb age agefbrth contracept, vce(hc2)
estimates store hc2
quietly regress ceb age agefbrth contracept, vce(hc3)
estimates store hc3
etable, estimates(nonRobust Robust hc2 hc3) column(estimates) ///
 cstat(_r_b, nformat(%9.4f)) cstat(_r_se) cstat(_r_z)  ///
 title("Modeling children ever born") note("legend: b/se/t")

regress ceb age agefbrth contracept, vce(cluster children)
estimates store Cluster
quietly regress ceb age agefbrth contracept, vce(hc2 children)
estimates store Clu_hc2
quietly regress ceb age agefbrth contracept, vce(hc3 children)
estimates store Clu_hc3
etable, estimates(nonRobust Robust Cluster Clu_hc2 Clu_hc3) ///
 column(estimates) cstat(_r_b, nformat(%9.4f)) cstat(_r_se) cstat(_r_z) ///
  title("Modeling children ever born") note("legend: b/se/t")


regress ceb age agefbrth contracept, vce(cluster children educ) clustertable
estimates store Cluster2
correlate children educ if e(sample)
etable, estimates(Cluster Cluster2) column(estimates) ///
cstat(_r_b, nformat(%9.4f)) cstat(_r_se) cstat(_r_z)  ///
title("One-way and two-way clustering") note("legend: b/se/t")

use ukrates, clear
summarize rs r20

quietly regress D.rs LD.r20
estimates store nonHAC
regress D.rs LD.r20, vce(hac bartlett 5)
estimates store HAC
etable, estimates(nonHAC HAC) column(estimates) cstat(_r_b, nformat(%9.4f)) ///
cstat(_r_se) cstat(_r_z) title("Modeling short-term interest rates") note("legend: b/se/t")


use hprice2a, clear
regress lprice rooms crime ldist
estat hettest, iid
estat hettest rooms crime ldist, iid
whitetst

regress lprice rooms crime ldist [aw=1/(c.rooms#c.rooms)]

use nedata, clear
summarize dpipc

regress dpipc year
predict double eps, residual
robvar eps, by(state)

by state, sort: egen sd_eps = sd(eps)
generate double gw_wt = 1/sd_eps^2
tabstat sd_eps gw_wt, by(state)

regress dpipc year [aw=gw_wt]

use pubschl, clear
summarize read_scr expn_stu comp_stu meal_pct enrl_tot

regress read_scr expn_stu comp_stu meal_pct

regress read_scr expn_stu comp_stu meal_pct [aw=enrl_tot]

use ukrates, clear
summarize rs r20

regress D.rs LD.r20
predict double eps, residual
estat bgodfrey, lags(6)
wntestq eps
ac eps

prais D.rs LD.r20, nolog

