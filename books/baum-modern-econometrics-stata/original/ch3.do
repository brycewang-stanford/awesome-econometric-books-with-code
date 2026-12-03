use parent, clear
sort family_id parent_id
list, noobs sepby(family_id)
use child, clear
sort family_id child_id
list, noobs sepby(family_id)

use parent, clear
joinby family_id using child
sort family_id parent_id child_id
list, noobs sepby(parent_id)

use parent, clear
bysort family_id: generate partner_id = parent_id[1] if _n == 2
drop if mi(partner_id)
joinby family_id using child
sort family_id parent_id child_id
list, noobs sepby(parent_id)

use mathpnl_wide, clear
preserve
stack expp1992 avgsal1992 expp1998 avgsal1998, into(expp sal) wide clear
scatter expp1992 expp1998 sal, m(oh x) /// 
title("School district expenditures versus average salaries") ///
xtitle("Average salaries") ytitle("Expenditures") ///
legend(position(5) ring(0) label(1 "1992") label(2 "1998"))
restore
graph display, xsize(4) ysize(3)

use mathpnl_long, clear
separate expp, by(year) veryshortlabel
summarize expp*

webuse grunfeld, clear
tsset
summarize mvalue invest kstock

preserve
collapse (mean) mvalue (sum) totinvYr=invest (mean) kstock, by(year)
tsline mvalue totinvYr kstock, title(Time-series data from Grunfeld) scheme(stsj)
restore

use grunfeldgaps, clear
xtdescribe

tsspell year, cond(D.year == 1)
egen nspell = max(_spell), by(company)
drop if nspell > 1
xtdescribe

use grunfeldgaps, clear
tsspell year, cond(D.year == 1)
replace _spell = F._spell if _spell == 0
egen maxspell = max(_seq + 1), by(company _spell)
drop if maxspell < 5
xtdescribe

webuse grunfeld, clear
recode year (1935/1939=1) (1040/1944=2) (1945/1949=3) (1950/1954=4), generate(quinq)
statsby mean=r(mean) sd=r(sd), by(quinq) saving(quinq, replace): summarize invest
use quinq, clear
list, noobs

webuse grunfeld, clear
drop if company > 4
mvcorr invest mvalue, window(5) generate(rho)
xtline rho, yline(0) yscale(range(-1 1)) scheme(stsj) ///
 byopts(title(Investment versus market value: Moving correlations by firm))

use reshapestate, clear
list, noobs separator(0)

reshape long pop, i(state) j(year)

list, noobs separator(0)

reshape wide pop, i(state) j(year)

list, noobs separator(0)

use medinc, clear
list rcat RACE *r if !mi(rcat), noobs separator(0)

frames reset
// load microdata file for Household Pulse week 52, Dec. 2022 (20% sample)
use pulse_week52, clear
summarize hhincome

// load population data
use pulse_week52, clear
frame create pop
frame pop: use pop2020_2023, clear
// load elections data
frame create election2020
frame election2020: use votes20, clear
// load median income data into separate frames
frame create medinc_R
frame medinc_R: use medinc, clear
frame medinc_R: drop if mi(rcat)
frame create medinc_A
frame medinc_A: use medinc, clear
frame medinc_A: drop if mi(acat)
frame create medinc_E
frame medinc_E: use medinc, clear
frame medinc_E: drop if mi(ecat)

// list available data in frames and save as .dtas
frames dir
frames save using_frames, frames(_all) replace

frames use using_frames, clear
// create link to elections data and get d_share
frlink m:1 STATE, frame(election2020)
frget d_share, from(election2020)
// create link to population data and get lpop and drate
frlink m:1 STATE, frame(pop)
frget lpop2022 drate2022, from(pop)
// create link to medinc data and get race category variable
frlink m:1 rcat, frame(medinc_R)
frget medinc_r medinc_del_r RACE, from(medinc_R)
// same for age, educ category variables
frlink m:1 acat, frame(medinc_A)
frget medinc_a medinc_del_a arange, from(medinc_A)
frlink m:1 ecat, frame(medinc_E)
frget medinc_e medinc_del_e educ, from(medinc_E)

tabstat hhincome medinc_r if !mi(hhincome), by(RACE) nototal
tabstat hhincome medinc_a if !mi(hhincome), by(arange) nototal
tabstat hhincome medinc_e if !mi(hhincome), by(educ) nototal

eststo clear
regress hhincome d_share lpop2022 drate2022 medinc_r medinc_del_r, vce(cluster STATE)
estimates store Race
regress hhincome d_share lpop2022 drate2022 medinc_a medinc_del_a, vce(cluster STATE)
estimates store Age
regress hhincome d_share lpop2022 drate2022 medinc_e medinc_del_e, vce(cluster STATE)
estimates store Education

label variable d_share "Democratic share, 2020"
label variable lpop2022 "Log(population), 2022"
label variable drate2022 "Death rate, 2022"
label variable medinc_r "Median income by race, 2022"
label variable medinc_del_r "% change median income by race, 2022"
label variable medinc_a "Median income by age, 2022"
label variable medinc_del_a "% change median income by age, 2022"
label variable medinc_e "Median income by education, 2022"
label variable medinc_del_e "% change median income by education, 2022"
quietly etable, estimates(Race Age Education) column(estimates) showstars showstarsnote ///
stars(0.1 "*" 0.03 "**" 0.01 "***") cstat(_r_b, nformat(%9.2f)) cstat(_r_z, nformat(%9.2f) sformat(%s)) ///
mstat(N) mstat(r2) mstat(rmse) note("{\it t} statistics in parentheses") ///
title("Household income versus median income by category") export(log/ch2.058tt.tex, tableonly replace)


generate cregion = frval(pop,cregion)
tabulate cregion

// illustrate fralias

fralias add census_region = cregion, from(pop)
fralias add census_division = cdivision, from(pop)
fralias describe
tabulate census_region
tabulate census_division

use census2d, clear
summarize

dtable pop medage marr divr i.region, nformat(%10.2f)

dtable pop medage marr divr, by(popsize) nformat(%10.2f)

dtable pop medage marr divr, by(popsize, nototal) nformat(%10.2f)

generate marr_rate = marr/(pop/100000)
generate divr_rate = divr/(pop/100000)
label variable marr_rate "Marriages per 100,000"
label variable divr_rate "Divorces per 100,000"
dtable pop medage marr_rate divr_rate, by(popsize, nototal tests) nformat(%10.2f)

dtable pop medage marr_rate divr_rate, by(region, nototal tests) nformat(%10.2f)

collect label levels region 1 "New England", modify
collect label levels region 2 "North Central", modify
collect notes "{it:t} test {it:p}-values shown."
collect title "US census data, 1980"
collect style title, font(, size(14))
collect preview

use bpress, clear
summarize

table agegrp
table (agegrp) (sex), nototal

table (sex) (agegrp), statistic(mean bp) nototal

table (agegrp) (when), statistic(mean bp) statistic(p50 bp) nototal
table (sex agegrp) (when), statistic(mean bp) statistic(p50 bp) nototal


table (sex agegrp) (result), command(Before=r(mu_1) ///
After=r(mu_2) Pvalue=r(p): ttest bp, by(when)) nototal nformat(%8.3f)


collect title "Effects of blood-pressure medication"
collect style title, font(, size(14))
collect notes "Two-sample {it:t} test based on fictional medical data"
collect preview
collect export ch3tb.docx, replace

collect export ch3tb.tex, replace tableonly
