* Cameron, Analysis of Economics Data (2022)
* Chapter 11 -- statistical inference for multiple regression (aed_ch11.do).
clear all
do aed_setup.do
parity_open ch11

use "$dd/AED_HOUSE.DTA", clear
local X size bedrooms bathrooms lotsize age monthsold
regress price `X'
pex sec11_1_full
test size = 50
ptest sec11_4_size50 F
local sqrtF = sqrt(r(F))
scalar tstat = (_b[size] - 50)/_se[size]
pnum sec11_4_t t tstat sqrtF `sqrtF' p 2*ttail(e(df_r),abs(tstat))

test bedrooms bathrooms lotsize age monthsold
ptest sec11_5_joint F
test bedrooms
ptest sec11_5_bedrooms F

* --- 11.6 overall and subset F
quietly regress price `X'
scalar Foverall = (e(mss)/e(df_m)) / (e(rss)/e(df_r))
pnum sec11_6_overall F Foverall p Ftail(e(df_m),e(df_r),Foverall) F_reported e(F)
scalar RSSu = e(rss)
scalar ku = e(df_m) + 1
scalar nminusku = e(df_r)
quietly regress price size
scalar RSSr = e(rss)
scalar kr = e(df_m) + 1
scalar Fsubset = ((RSSr-RSSu)/(ku-kr)) / (RSSu/nminusku)
pnum sec11_6_subset F Fsubset p Ftail(ku-kr,nminusku,Fsubset) q ku-kr df_r nminusku

* --- 11.7 Table 11.3
regress price size bedrooms
pex sec11_7_reg

parity_close
