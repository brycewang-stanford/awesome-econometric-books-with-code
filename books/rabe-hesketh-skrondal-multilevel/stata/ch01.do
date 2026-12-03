* Chapter 1 -- Review of linear regression (faculty salaries)
* Reference run for ch01_linear_regression.py; after the book's ch1.do.
do rh_setup
parity_open ch01
use "$ml/faculty", clear

* 1.3 Independent-samples t test
ttest salary, by(male)
pnum sec1_3_ttest t r(t) df r(df_t) p r(p) se r(se)
ttest salary, by(male) unequal
pnum sec1_3_ttest_uneq t r(t) df r(df_t) p r(p) se r(se)

* 1.4 One-way ANOVA
anova salary male
pnum sec1_4_anova F e(F) df_m e(df_m) df_r e(df_r) rmse e(rmse)
quietly regress salary i.male
margins male
pmg sec1_4_margins

* 1.5 Simple linear regression
regress salary market
pex sec1_5_market
egen mn_market = mean(market)
generate marketc = market - mn_market
regress salary marketc
pex sec1_5_marketc
pnum sec1_5_fit r2 e(r2) rmse e(rmse) F e(F)

* 1.6 Dummy variables
regress salary male
pex sec1_6_male
regress salary male, vce(robust)
pex sec1_6_male_robust

* 1.7 Multiple linear regression
regress salary male marketc
pex sec1_7_two
regress salary male marketc yearsdg
pex sec1_7_three
regress salary i.male marketc yearsdg
margins male, at(marketc=0 yearsdg=10)
pmg sec1_7_margins_at
margins male
pmg sec1_7_margins

* 1.8 Interactions
generate male_years = male*yearsdg
regress salary male marketc yearsdg male_years
pex sec1_8_inter
lincom male + male_years*10
plc sec1_8_lincom
regress salary marketc i.male##c.yearsdg
margins male, at(marketc=0 yearsdg=(0(10)40))
pmg sec1_8_margins

* 1.9 Dummies for more than two groups
generate associate = rank==2 if !missing(rank)
generate full = rank==3 if !missing(rank)
regress salary associate full
pex sec1_9_rank
lincom _cons + associate
plc sec1_9_lc_assoc
lincom full-associate
plc sec1_9_lc_full_assoc
anova salary rank
pnum sec1_9_anova F e(F) df_m e(df_m) df_r e(df_r)
regress salary male marketc yearsdg male_years associate full
pex sec1_9_full_model
testparm associate full
ptest sec1_9_testparm
lincom male + male_years*10
plc sec1_9_lincom

* 1.10 Other types of interactions
generate male_assoc = male*associate
generate male_full = male*full
regress salary male marketc yearsdg associate full male_assoc male_full
pex sec1_10_dummy_inter
testparm male_assoc male_full
ptest sec1_10_testparm
generate market_yrs = marketc*yearsdg
regress salary male marketc yearsdg associate full market_yrs
pex sec1_10_cont_inter

* 1.11 Nonlinear effects
generate yearsdg2 = yearsdg^2
regress salary male marketc yearsdg male_years associate full market_yrs yearsdg2
pex sec1_11_quadratic

parity_close
