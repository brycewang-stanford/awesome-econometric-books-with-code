* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 15 (ch15.do).
clear all
do hrpa_setup.do
parity_open ch15

import delimited using "$csv/selection.csv", clear asdouble case(preserve)
logit Hire Test
pex ex15_1_mle
logit Hire GPA Int Pres Test
pex ex15_1_all_mle
logit Hire Test GPA
pex ex15_1_dag_mle

bayes, rseed(123) prior({Hire:}, normal(0, 10000)): logit Hire Test
pmcmc ex15_2
bayestest interval {Hire:Test}, lower(0)
bayes, rseed(123) prior({Hire:}, normal(0, 10000)): logit Hire GPA Int Pres Test
pmcmc ex15_3
bayes, rseed(123) prior({Hire:}, normal(0, 10000)): logit Hire Test GPA
pmcmc ex15_4
bayestest interval {Hire:Test}, lower(0)

parity_close
