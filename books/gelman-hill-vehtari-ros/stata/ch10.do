* Regression and Other Stories, Chapter 10 -- Stata reference run.
do ros_setup.do
parity_open ch10
rosuse kidiq
regress kid_score mom_hs
pex sec10_1_kid_hs
regress kid_score mom_iq
pex sec10_2_kid_iq
regress kid_score mom_hs mom_iq
pex sec10_3_kid_hs_iq
regress kid_score mom_hs mom_iq c.mom_hs#c.mom_iq
pex sec10_4_kid_inter
regress kid_score i.mom_work
pex sec10_5_kid_work
bayes, prior({kid_score:mom_hs mom_iq _cons}, normal(0, 10000)) prior({sigma2}, igamma(0.01, 0.01)) ///
    mcmcsize(50000) burnin(5000) rseed(10) dots(0): regress kid_score mom_hs mom_iq
pmcmc sec10_10_kid_bayes
rosuse earnings
generate double c_height = height - 66
encode ethnicity, generate(eth)
regress weight i.eth c_height male
pex sec10_6_weight_eth
rosuse congress
regress v88_adj v86_adj inc88
pex sec10_7_congress88
rosuse beauty
regress eval beauty female
pex sec10_8_beauty_female
regress eval beauty female c.beauty#c.female
pex sec10_9_beauty_inter
parity_close
