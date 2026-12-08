* Greene, Econometric Analysis (8th ed.), Chapter 3 (ch03.do).
clear all
do gr_setup.do
parity_open ch03

* 3.1 investment equation
grload F3.1
regress RealInv Trend RealGNP
pex sec3_1
regress RealInv Trend
pex sec3_1_trend
regress RealInv Trend RealGNP Interest Infl
pex sec3_1_full
local r2 = e(r2)
local rss = e(rss)
local F = e(F)

* 3.2 simple and partial correlations
quietly correlate RealInv Trend RealGNP Interest Infl
matrix C = r(C)
pnum sec3_2_simple Trend C[1,2] RealGNP C[1,3] Interest C[1,4] Infl C[1,5]
quietly pcorr RealInv Trend RealGNP Interest Infl
matrix P = r(p_corr)
pnum sec3_2_partial Trend P[1,1] RealGNP P[2,1] Interest P[3,1] Infl P[4,1]

* 3.4 analysis of variance
pnum sec3_4 r2 `r2' rss `rss' F `F'

* 3.3 consumption function
grload F2.1
regress C X
pnum sec3_3_anova r2 e(r2) mss e(mss) rss e(rss)
regress C X if W == 0
pex sec3_3_peace
regress C X W
pex sec3_3_war

parity_close
