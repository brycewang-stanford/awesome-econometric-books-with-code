* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 6
* (original/AHE_2ed_Ch_6.do): duration models of smoking initiation, cessation and lifespan.
clear all
do ahe_setup.do
parity_open ch06

use "$dd/AHE_2ed_Ch_6.dta", clear
gen agestart = .
replace agestart = agestrt*10
drop if regfag==1 & agestart==0
gen start = .
replace start = 1 if agestart>0
replace start = 0 if start==.
gen starting = agestart if start==1
replace starting = age if start==0
gen quit = .
replace quit = 1 if exfag==1 & exfagan<98
replace quit = 0 if regfag==1
gen seenmdy = mdy(seenmth, seenday, seenyr+1900)
generate birthmdy = mdy(birthmth,birthday,birthyr+1800) if birthyr>=87
replace birthmdy = mdy(birthmth,birthday,birthyr+1900) if birthyr<87
gen startmdy = birthmdy+(agestart*365.25) if start==1
replace startmdy = birthmdy+(17*365.25) if start==0
gen strtyear = year(startmdy)
gen year = strtyear-1904
gen lnyear = ln(year)
gen sm_years = (seenmdy-startmdy)/365.25 if quit==0
replace sm_years = (seenmdy-startmdy-(exfagan*365.25))/365.25 if quit==1
gen sm_years2 = round(sm_years,1)
drop sm_years
rename sm_years2 sm_years
generate ageATcens = (mdy(4,1,2005) - birthmdy) / 365.25 if death==0
gen lifespan = .
replace lifespan = deathage if death==1
replace lifespan = ageATcens if death==0
drop if sm_years<=0
drop if exfag==1 & exfagan==.
drop if exfag==1 & agestart==0
psumm sec6_5_summ age death deathage start quit starting sm_years lifespan

gen lnage = ln(age)
global xstart "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth rural suburb mothsmo fathsmo bothsmo smother male lnage"
global xquit "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth widow sepdiv single part unemp sick retd keephse wkshft1 rural suburb housown hou mothsmo fathsmo bothsmo smother male lnage lnyear"

* smoking initiation: whole sample
stset starting, failure(start)
pkm sec6_6_km_start 10 15 18 20 25 30 40
streg $xstart, d(exp) time
pst sec6_6_start_exp
streg $xstart, d(w) time
pst sec6_6_start_weib
streg $xstart, d(lognormal)
pst sec6_6_start_lnorm
streg $xstart, d(loglogistic)
pst sec6_6_start_llog
predict double md, median time
predict double mn, mean time
quietly summ mn
local a = r(mean)
quietly summ md
pnum sec6_6_start_llog_pred mean `a' median r(mean)
drop md mn

* smoking initiation: starters only
stset starting if start==1, failure(start)
streg $xstart, d(exp) time
pst sec6_6_starters_exp
streg $xstart, d(w) time
pst sec6_6_starters_weib
streg $xstart, d(lognormal)
pst sec6_6_starters_lnorm
streg $xstart, d(loglogistic)
pst sec6_6_starters_llog
predict double md, median time
predict double mn, mean time
quietly summ mn
local a = r(mean)
quietly summ md
pnum sec6_6_starters_llog_pred mean `a' median r(mean)
drop md mn

* smoking cessation
stset sm_years, failure(quit)
pkm sec6_7_km_quit 5 10 20 30 40 50
streg $xquit, d(exp) time
pst sec6_7_quit_exp
streg $xquit, d(w) time
pst sec6_7_quit_weib
predict double md, median time
predict double mn, mean time
quietly summ mn
local a = r(mean)
quietly summ md
pnum sec6_7_quit_weib_pred mean `a' median r(mean)
drop md mn
streg $xquit, d(lognormal)
pst sec6_7_quit_lnorm
streg $xquit, d(loglogistic)
pst sec6_7_quit_llog

* lifespan (delayed entry at the age of the interview): Kaplan-Meier and parametric models
replace quit = 0 if quit==.
stset lifespan, failure(death) enter(age)
pkm sec6_8_km_life 50 60 70 75 80 85 90
global xls "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth part unemp sick retd keephse wkshft1 rural suburb male lnage start quit"
streg $xls, d(exp) time
pst sec6_8_life_exp
streg $xls, d(w) time
pst sec6_8_life_weib
streg $xls, d(lognormal)
pst sec6_8_life_lnorm
streg $xls, d(loglogistic)
pst sec6_8_life_llog
streg $xls, d(gompertz) nohr
pst sec6_8_life_gomp
predict double md, median time
quietly summ md
pnum sec6_8_life_gomp_pred median r(mean)
drop md

parity_close
