* Adams, Learning Microeconometrics with R -- Introduction (ch00.do).
clear all
do adm_setup.do
parity_open ch00

import delimited "$adm/minimum_wage.csv", varnames(1) asdouble clear
rename (minimumwage unemploymentrate) (minwage unemp)
regress unemp minwage
pex sec0_1_lm
quietly summarize unemp
pnum sec0_1_effect a1 (15-7.25)*_b[minwage] rel (15-7.25)*_b[minwage]/r(mean)

parity_close
