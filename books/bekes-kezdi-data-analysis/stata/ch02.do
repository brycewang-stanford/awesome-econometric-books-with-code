* Békés and Kézdi, Chapter 2 -- preparing data (ch02.do).
* After the authors' ch02-hotels-data-prep.do, ch02-football-manager-success.do
* and ch02-immunization-crosscountry.do.
clear all
do bk_setup.do
parity_open ch02

* ---- 2.1 hotels: the tidy file
use "$bk/hotels-vienna.dta", clear
keep hotel_id price accommodation_type distance stars rating rating_count
tabulate accommodation_type
ptab ex2_1_types accommodation_type
keep if accommodation_type == "Hotel"
pnum ex2_1_nhotels N _N

* ---- 2.1 hotels: the raw booking data
import delimited using "$bk/hotelbookingdata-vienna.csv", clear asdouble
pnum ex2_1_raw N _N
destring center1distance, generate(distance) ignore(" miles")
destring center2distance, generate(distance_alter) ignore(" miles")
split accommodationtype, p("@")
drop accommodationtype1 accommodationtype
rename accommodationtype2 accommodation_type
generate nnights = 1
replace nnights = 4 if price_night=="price for 4 nights"
generate rating = substr(guestreviewsrating, 1, strpos(guestreviewsrating, " ") - 1)
destring rating, replace
destring rating_reviewcount, gen(rating_count) force
rename rating2_ta ratingta
rename rating2_ta_reviewcount ratingta_count
rename addresscountryname country
rename s_city city
rename starrating stars
ptab ex2_1_stars_raw stars
replace stars = . if stars==0
drop if hotel_id==.
drop center2distance center1distance price_night guestreviewsrating rating_reviewcount
duplicates report
quietly duplicates tag, generate(dup)
quietly duplicates report
local surplus = r(N) - r(unique_value)
drop dup
duplicates drop
local ndedup = _N
drop if hotel_id==. | price==.
quietly count if rating_count == .
pnum ex2_1_clean surplus `surplus' N_dedup `ndedup' N _N missing_rating_count r(N)
summarize
foreach v in hotel_id price distance distance_alter stars rating rating_count scarce_room offer year month weekend holiday nnights {
    quietly summarize `v'
    pnum ex2_1_summarize N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
generate misrating = rating_count ==.
tabulate accommodation_type misrating, sum(price) mean
quietly levelsof accommodation_type, local(types)
local k 0
foreach a of local types {
    local ++k
    forvalues m = 0/1 {
        quietly summarize price if accommodation_type == "`a'" & misrating == `m'
        if r(N) > 0 pnum ex2_1_misrating size`k'_`m' r(N) mean`k'_`m' r(mean)
    }
}

* ---- 2.2 football managers
use "$bk/epl_games.dta", clear
local g = _N
quietly count if season == 2016
local g16 = r(N)
use "$bk/epl_teams_games.dta", clear
local tg = _N
quietly count if season == 2016
local tg16 = r(N)
use "$bk/football_managers.dta", clear
pnum ex2_2_tables games `g' games_2016 `g16' team_games `tg' team_games_2016 `tg16' managers _N

use "$bk/football_managers_workfile.dta", clear
sort season team
bysort team manager_id: egen manager_games = count(_n)
bysort team manager_id: egen manager_points = sum(points)
generate manager_win_ratio = manager_points / manager_games
collapse (mean) manager_games manager_points manager_win_ratio, by(manager_name team)
* ties broken by the number of games, so that the order is unique
gsort -manager_win_ratio manager_games
list if manager_win_ratio >= 2
quietly count if manager_win_ratio >= 2
local ntop = r(N)
pnum ex2_2_top N_pairs _N N_top `ntop'
forvalues i = 1/`ntop' {
    pnum ex2_2_top ratio`i' manager_win_ratio[`i']
}
forvalues i = 1/`ntop' {
    pnum ex2_2_top games`i' manager_games[`i']
}

* ---- 2.3 immunization, long and wide
use "$bk/worldbank-immunization-panel.dta", clear
keep countryname year imm gdppc
keep if imm!=.
keep if year>=2015
keep if countryname=="Pakistan" | countryname=="India"
sort countryname year
list
reshape wide imm gdppc, i(countryname) j(year)
order countryname imm* gdp*
list
forvalues r = 1/`=_N' {
    foreach v of varlist imm* gdppc* {
        pnum ex2_3_wide `v'_`r' `v'[`r']
    }
}

parity_close
