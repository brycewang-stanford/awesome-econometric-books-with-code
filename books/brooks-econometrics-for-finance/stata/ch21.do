* Brooks, Chapter 21 -- panel data (ch21.do)
clear all
do bf_setup.do
parity_open ch21
use "$bf/panelx.dta", clear
quietly summarize return
local n = r(N)
local m = r(mean)
local s = r(sd)
quietly summarize beta
pnum sec21_0_describe n_ret `n' mean_ret `m' sd_ret `s' n_beta r(N) mean_beta r(mean) sd_beta r(sd)
drop if missing(return, beta)
xtset firm_ident year
regress return beta
pex sec21_1_pooled
xtreg return beta, fe
pex sec21_2_fe
xtreg return beta, re
pex sec21_3_re
parity_close
