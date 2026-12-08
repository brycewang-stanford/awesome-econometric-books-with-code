* Train, Discrete Choice Methods with Simulation, Chapter 6 (ch06.do):
* Exercise 3, mixed logit on the Electricity data. SSC mixlogit (Hole):
* ssc install mixlogit. Its Halton draws (nrep(100) burn(15)) are the draws of
* sp.mixlogit(n_draws=100, halton_burn=15, halton_shift=False).
clear all
do dcm_setup.do
parity_open ch06

import delimited using "$csv/Electricity.csv", clear asdouble
gen chid = _n
reshape long pf cl loc wk tod seas, i(chid) j(alt)
gen chosen = choice == alt
sort chid alt
local mix group(chid) id(id) nrep(100) burn(15)

* (a) all six coefficients normal
mixlogit chosen, rand(pf cl loc wk tod seas) `mix'
* the sign of a standard deviation is not identified: report it positive
psd ex6_1 pf cl loc wk tod seas
nlcom _b[Mean:cl]/_b[Mean:pf]
pnl ex6_1_wtp
psc ex6_1_neg_cl normal(-_b[Mean:cl]/abs(_b[SD:cl]))
psc ex6_1_neg_pf normal(-_b[Mean:pf]/abs(_b[SD:pf]))

* (b) price coefficient fixed
mixlogit chosen pf, rand(cl loc wk tod seas) `mix'
psd ex6_2 pf cl loc wk tod seas

parity_close
