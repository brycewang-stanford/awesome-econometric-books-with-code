* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 1 --
* juststata-1.do, juststata-2.do, juststata-3.do and juststata-5.do.
clear all
do bk_setup.do
parity_open ch01

* 1.1  juststata-1.do
use "$ITSUS_DATA/auto", clear
psum sec1_1_summ price mpg rep78 headroom trunk weight length turn displacement gear_ratio foreign
count if foreign == 0
local n0 = r(N)
count if foreign == 1
pnum sec1_1_tab domestic `n0' foreign r(N)
quietly summarize mpg if foreign == 0
local m0 = r(mean)
local s0 = r(sd)
quietly summarize mpg if foreign == 1
local m1 = r(mean)
local s1 = r(sd)
quietly summarize mpg
pnum sec1_1_table mean0 `m0' mean1 `m1' total r(mean) sd0 `s0' sd1 `s1' sdtotal r(sd)
ttest mpg, by(foreign)
pnum sec1_1_ttest t r(t) df r(df_t) diff r(mu_1)-r(mu_2) se r(se) p r(p)
ttest mpg, by(foreign) unequal
pnum sec1_1_ttest_unequal t r(t) df r(df_t) diff r(mu_1)-r(mu_2) se r(se) p r(p)

* 1.2  juststata-2.do
sysuse auto, clear
egen avgmpg = mean(mpg), by(foreign)
by foreign, sort: summarize mpg avgmpg
sort make
use "$ITSUS_DATA/auto", clear
egen avgmpg = mean(mpg), by(foreign)
quietly summarize avgmpg if foreign == 0
local a0 = r(mean)
quietly summarize avgmpg if foreign == 1
pnum sec1_2_egen avg0 `a0' avg1 r(mean) pct5 100*mpg[5]/avgmpg[5]

* 1.3  juststata-3.do
use "$ITSUS_DATA/wbdata", clear
psum sec1_3_year year
count if year==2011
psc sec1_3_count2011 r(N)
generate degmin = real(substr(degrees,1,index(degrees,"/")-1))
generate degmax = real(substr(degrees,index(degrees,"/")+1,.))
psum sec1_3_degrees degmin degmax
count if degrees!=""
psc sec1_3_degrees_n r(N)
levelsof year, local(years)
foreach y of local years {
    quietly count if year == `y' & !missing(gnppcap)
    pnum sec1_3_table y`y' r(N)
}
summarize gnppcap if year==2007, detail
preserve
keep if year == 2007
psum sec1_3_gnp2007 gnppcap
psum sec1_3_girls2007 girlstoboys
restore

* 1.5  juststata-5.do
clear
input month day year
1 1 1492
1 2 1492
1 3 1492
end
generate date = mdy(month,day,year)
generate week = week(date)
generate dow = dow(date)
generate doy = doy(date)
generate mofd = mofd(date)
pnum sec1_5_dates d1 date[1] d2 date[2] d3 date[3] e1960 mdy(1,2,1960) e1959 mdy(12,31,1959)
pnum sec1_5_dates d2009 date("3/27/2009","MDY") dow1 dow[1] doy1 doy[1] week1 week[1] mofd1 mofd[1]

parity_close
