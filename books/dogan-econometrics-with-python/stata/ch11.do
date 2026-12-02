* Dogan and Taspinar, Introduction to Econometrics with Python, Chapter 11 --
* economic questions and data (ch11.do).
clear all
do dg_setup.do
parity_open ch11

import delimited "$dg/caschool.csv", asdouble clear
psum sec11_1_caschool testscr str expn_stu el_pct

import excel "$dg/tsdata.xlsx", firstrow clear
psum sec11_2_tsdata YGROWTH RSPREAD
quietly summarize RECESSION
local rec = r(sum)
local T = _N
pnum sec11_2_last YGROWTH YGROWTH[_N] RSPREAD RSPREAD[_N] recession_quarters `rec' T `T'

import excel "$dg/cig_ch12.xlsx", firstrow clear
psum sec11_3_cig packpc avgprs taxs
keep if year == 1995
psum sec11_3_cig_1995 packpc avgprs taxs

parity_close
