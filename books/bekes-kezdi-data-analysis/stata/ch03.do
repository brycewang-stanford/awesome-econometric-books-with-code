* Békés and Kézdi, Chapter 3 -- exploratory data analysis (ch03.do).
* After the authors' ch03-*.do files.
clear all
do bk_setup.do
parity_open ch03

* ---- 3.1 hotels in Vienna
use "$bk/hotels-vienna.dta", clear
keep if city == "Vienna"
keep if accommodation_type == "Hotel"
pnum ex3_1_n N _N
ptab ex3_1_stars stars
use "$bk/hotels-vienna.dta", clear
keep if accommodation_type == "Hotel"
keep if stars >= 3 & stars <= 4
keep if price < 1000
table city stars, statistic(frequency) nototals
pnum ex3_1_filtered N _N
quietly levelsof stars, local(levels)
foreach s of local levels {
    quietly count if stars == `s'
    pnum ex3_1_filtered n_`=100*`s'' r(N)
}
pstat ex3_1_price price, s(N mean sd min p25 p50 p75 max)
quietly count if distance > 8
local far = r(N)
drop if distance > 8
tabulate city_actual
ptab ex3_1_city_actual city_actual
quietly count if city_actual == "Vienna"
pnum ex3_1_final far `far' N r(N)

* ---- 3.2 Vienna vs London
use "$bk/hotels-europe_price", clear
merge m:m hotel_id using "$bk/hotels-europe_features.dta", nogen
keep if year==2017 & month==11 & weekend==0
keep if city== "Vienna" | city=="London"
keep if accommodation_type== "Hotel"
keep if stars>=3 & stars<=4
keep if city_actual== "Vienna" | city_actual=="London"
keep if price<1000
tabulate city
ptab ex3_2_city city
tabstat price, s(n mean median min max sd) by(city) format(%4.2f)
pstat ex3_2_price price, s(N mean p50 min max sd skewness) by(city)
quietly summarize price if city=="London", detail
local l = (r(mean) - r(p50)) / r(sd)
quietly summarize price if city=="Vienna", detail
pnum ex3_2_skew London `l' Vienna (r(mean)-r(p50))/r(sd)

* ---- 3.3 home team advantage
use "$bk/epl_games.dta", clear
keep if season == 2016
generate home_goaladv = goals_home - goals_away
generate home_goaldir = -1 if home_goaladv<0
replace home_goaldir = 0 if home_goaladv==0
replace home_goaldir = 1 if home_goaladv>0
tabstat home_goaladv, s(mean sd n) format(%4.1f)
pstat ex3_3_goaladv home_goaladv, s(mean sd N)
tabulate home_goaldir
ptab ex3_3_dir home_goaldir

* ---- 3.4 height and income
use "$bk/hrs_height_income.dta", clear
local w "age>=55 & age<60 & female==1"
summarize height if `w'
pstat ex3_4_height height if `w', s(N mean sd min max)
tabulate height if height>1.80 & `w', mis
ptab ex3_4_tall height if height>1.80 & `w'
pstat ex3_4_height13 height if `w' & height>1.3, s(N mean sd min max)
quietly count if `w'
local n = r(N)
quietly count if `w' & hhincome<1
local b1 = r(N)
quietly count if `w' & hhincome>1000 & hhincome!=.
local a1000 = r(N)
quietly count if `w' & hhincome==.
local m = r(N)
quietly count if `w' & hhincome>1 & hhincome<1000
pnum ex3_4_income_counts N `n' below1 `b1' above1000 `a1000' missing `m' between r(N)
pstat ex3_4_income hhincome if `w' & hhincome>1 & hhincome<1000, s(N mean sd p50 skewness)
generate lnincome = ln(hhincome)
pstat ex3_4_lnincome lnincome if `w' & lnincome>0 & hhincome<1000, s(N mean sd p50 skewness)

* ---- 3.5 Japanese cities
import delimited using "$bk/city-size-japan.csv", clear asdouble
summarize
generate pop = pop_2015/1000
generate lnpop = ln(pop)
gsort -pop
generate rank = _n
generate lnrank = ln(rank)
regress lnrank lnpop
pex ex3_5_zipf
foreach x in 200 300 600 900 {
    quietly count if pop >= `x'*(1-0.2) & pop <= `x'*(1+0.2)
    pnum ex3_5_counts x`x' r(N)
}

* ---- 3.6 simulated distributions (draws from bk_sim.py)
import delimited using "$bk/sim/ch03_distributions.csv", clear asdouble
foreach v in bernoulli rbinomial runif rnormal lognormal {
    quietly summarize `v'
    pnum ex3_6_sim mean_`v' r(mean) std_`v' r(sd)
}
clear
set obs 100000
generate x = _n
generate powerlaw = 1*x^(-6)
quietly summarize powerlaw, d
replace powerlaw = powerlaw/r(sum)
summarize powerlaw, d
pstat ex3_6_powerlaw powerlaw, s(N mean sd p75 max skewness)

parity_close
