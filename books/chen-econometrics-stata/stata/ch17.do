* 陈强《计量经济学及Stata应用》第2版, Chapter 17: Difference in differences
* (Chapter_17.do): the Grand Canal closure of 1826 and rebellions in Qing China
* (Cao and Chen 2022). The graphs (hist, twoway, the parallel-trend plots and
* coefplot) and esttab are left out; the collapsed means behind the trend plots
* are exported instead.
clear all
do cq_setup.do
parity_open ch17

use "$cq/cao_chen.dta", clear
xtset county year

* 17.x Transforming the dependent variable
tab rebel_num
forvalues k = 0/3 {
    count if rebel_num == `k'
    pnum sec17_1_tab n`k' r(N)
}
gen rebel_density = rebel_num / (pop1600/1000000)
sum rebel_density
pnum sec17_1_density mean r(mean) sd r(sd) min r(min) max r(max) N r(N)
gen rebel = asinh(rebel_density)
sum rebel
pnum sec17_1_rebel mean r(mean) sd r(sd) min r(min) max r(max) N r(N)

* Parallel-trend plot for each year: the means behind it
preserve
collapse (mean) mean_year=rebel, by(canal year)
sum mean_year if canal == 1
pnum sec17_2_year_canal mean r(mean) sd r(sd) N r(N)
sum mean_year if canal == 0
pnum sec17_2_year_other mean r(mean) sd r(sd) N r(N)
restore

* Parallel-trend plot for each decade
gen period = floor((year-1826)/10)*10
replace period = -60 if period < -60
tabstat year, by(period) stat(min max) nototal save
forvalues j = 1/15 {
    matrix S = r(Stat`j')
    pnum sec17_2_period_years min`j' S[1,1] max`j' S[2,1]
}
tab period, gen(period)

preserve
collapse (mean) mean_decade=rebel if period < 80, by(canal period)
forvalues c = 0/1 {
    forvalues j = 1/14 {
        pnum sec17_2_decade_c`c' m`j' mean_decade[`=(`c')*14+`j'']
    }
}
restore

* Parallel-trend test, period < 80
global cov larea_after rug_after disaster disaster_after flood drought flood_after drought_after popden1600_after maize maize_after sweetpotato sweetpotato_after wheat_after rice_after

reghdfe rebel c.canal#(c.period2-period14) $cov if period < 80, absorb(i.county i.year c.prerebel#i.year i.prov#i.year) cluster(county)
pex sec17_3_event
pnum sec17_3_event_fit r2 e(r2) r2_within e(r2_within) N_clust e(N_clust)
test c.canal#c.period2 c.canal#c.period3 c.canal#c.period4 c.canal#c.period5 c.canal#c.period6
pnum sec17_3_pretest F r(F) p r(p) df_r r(df_r)

* Table 3: baseline results
reghdfe rebel canal_post, absorb(i.county i.year) cluster(county)
pex sec17_4_fe
pnum sec17_4_fe_fit r2 e(r2) r2_within e(r2_within)

reghdfe rebel canal_post, absorb(i.county i.year c.prerebel#i.year) cluster(county)
pex sec17_4_prerebel
pnum sec17_4_prerebel_fit r2 e(r2) r2_within e(r2_within)

reghdfe rebel canal_post, absorb(i.county i.year c.prerebel#i.year i.prov#i.year) cluster(county)
pex sec17_4_prov
pnum sec17_4_prov_fit r2 e(r2) r2_within e(r2_within)

reghdfe rebel canal_post, absorb(i.county i.year c.prerebel#i.year i.prov#i.year i.pref#c.year)
pex sec17_4_pref
pnum sec17_4_pref_fit r2 e(r2) r2_within e(r2_within)

reghdfe rebel canal_post $cov, absorb(i.county i.year c.prerebel#i.year i.prov#i.year i.pref#c.year) cluster(county)
pex sec17_4_cov
pnum sec17_4_cov_fit r2 e(r2) r2_within e(r2_within)

parity_close
