* Huber, Causal Analysis (2023), Chapter 8 -- Stata reference run.
* The author's Stata code for R examples 42-43 (original/causal_analysis_stata_code.do)
* plus the export lines. Only the point estimates are exported: the placebo
* standard errors depend on the random placebo draws. Package: sdid (SSC).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
parity_open ch08

* 42 synthetic difference-in-differences (California, Proposition 99)
import delimited "$hca/csv/california_prop99.csv", clear asdouble case(lower)
set seed 1
sdid packspercapita state year treated, vce(placebo)
psc ex8_42 e(ATT)

* 43 synthetic control
set seed 1
sdid packspercapita state year treated, method(sc) vce(placebo)
psc ex8_43 e(ATT)

parity_close
