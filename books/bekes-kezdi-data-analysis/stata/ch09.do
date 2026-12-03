* Békés and Kézdi, Chapter 9 -- generalizing results of a regression (ch09.do).
* After the authors' ch09-earnings-inference.do and ch09-hotels-externalvalid.do;
* the bootstrap samples are the row numbers drawn in bk_sim.py.
clear all
do bk_setup.do
parity_open ch09

* ---- 9.1 earnings
use "$bk/morg-2014-emp.dta", clear
generate female = (sex == 2)
generate w = earnwke / uhours
generate lnw = ln(w)
generate sample = 0
replace sample = 1 if occ2012 == 0735
replace sample = 2 if occ2012 >= 1005 & occ2012 <= 1240
local n = _N
quietly count if sample == 0
local n0 = r(N)
quietly count if sample == 1
local n1 = r(N)
quietly count if sample == 2
pnum ex9_1_samples N `n' n0 `n0' n1 `n1' n2 r(N)
keep if sample == 1
tabstat earnwke uhours w, statistics(mean min p5 p50 p95 max n) columns(statistics)
foreach v in earnwke uhours w {
    quietly summarize `v', detail
    pnum ex9_1_tabstat mean_`v' r(mean) min_`v' r(min) p5_`v' r(p5) p50_`v' r(p50) p95_`v' r(p95) max_`v' r(max) N_`v' r(N)
}
quietly count if female == 1
pnum ex9_1_female women r(N) men _N-r(N)
regress lnw female
pex ex9_1_reg
regress lnw female, robust
pex ex9_1_reg_robust

preserve
mata: y = st_data(., "lnw"); x = st_data(., "female")
use "$bk/sim/ch09_bootstrap.dta", clear
mata: I = st_data(., .)
clear
mata:
B = J(rows(I), 1, .)
for (r = 1; r <= rows(I); r++) {
    k = I[r, .]'
    xx = (x[k], J(rows(k), 1, 1))
    bb = invsym(cross(xx, xx)) * cross(xx, y[k])
    B[r] = bb[1]
}
end
getmata b_female = B
summarize b_female
pnum ex9_1_bootstrap mean r(mean) se r(sd) N r(N)
restore

generate agesq = age^2
mkspline agesp1 30 agesp2 40 agesp3 = age
regress lnw age, robust
pex ex9_2_linear
regress lnw age agesq, robust
pex ex9_2_quadratic
foreach a in 25 35 45 55 {
    lincom _cons + `a'*age + `=`a'*`a''*agesq
    plc ex9_2_pred_quad`a'
}
regress lnw agesp*, robust
pex ex9_2_spline
foreach a in 25 35 45 55 {
    lincom _cons + `=min(`a',30)'*agesp1 + `=min(max(`a'-30,0),10)'*agesp2 + `=max(`a'-40,0)'*agesp3
    plc ex9_2_pred_spline`a'
}

* ---- 9.2 hotels in Europe: external validity
use "$bk/hotels-europe_price", clear
merge m:m hotel_id using "$bk/hotels-europe_features.dta", nogen
keep if inlist(city_actual, "Vienna", "Amsterdam", "Barcelona")
keep if inlist(accommodation_type, "Hotel", "Apartment")
drop if nnights==4
drop if price>1000
quietly duplicates report
local dups = r(N) - r(unique_value)
duplicates drop
generate date = ""
replace date = "2017-NOV-weekday" if month==11 & weekend==0
replace date = "2017-NOV-weekend" if month==11 & weekend==1
replace date = "2017-DEC-holiday" if month==12 & holiday==1
replace date = "2018-JUNE-weekend" if month==6 & weekend==1
drop if date==""
pnum ex9_3_sample dups `dups' N _N
foreach v in city date {
    quietly levelsof `v', local(levels)
    foreach l of local levels {
        quietly count if `v' == "`l'"
        pnum ex9_3_sample n_`l' r(N)
    }
}
generate lnprice = ln(price)
keep hotel_id date city accommodation_type stars rating distance price lnprice
mkspline dist_0_2 2 dist_2_7 = distance
tempfile work
save `work'

keep if stars>=3 & stars<=4
keep if accommodation_type=="Hotel"
keep if city=="Vienna"
tabstat price, s(min max p50 mean n) by(date) format(%4.1f)
local dates `""2017-NOV-weekday" "2017-NOV-weekend" "2017-DEC-holiday" "2018-JUNE-weekend""'
local k 0
foreach d of local dates {
    quietly summarize price if date == "`d'", detail
    pnum ex9_3_price_by_date min_`k' r(min) max_`k' r(max) p50_`k' r(p50) mean_`k' r(mean) N_`k' r(N)
    local ++k
}
local k 0
foreach d of local dates {
    local ++k
    regress lnprice dist_0_2 dist_2_7 if date=="`d'", robust
    pex ex9_3_date`k'
}
egen hotelcount = count(price), by(hotel_id)
keep if hotelcount==4
local k 0
foreach d of local dates {
    local ++k
    regress lnprice dist_0_2 dist_2_7 if date=="`d'", robust
    pex ex9_3_balanced`k'
}
keep if date=="2017-NOV-weekday" | date=="2017-NOV-weekend"
generate we = date=="2017-NOV-weekend"
regress lnprice we c.dist_0_2##we c.dist_2_7##we, robust
pex ex9_3_interact

use `work', clear
keep if stars>=3 & stars<=4
keep if accommodation_type=="Hotel"
keep if date=="2017-NOV-weekday"
foreach c in Vienna Amsterdam Barcelona {
    regress lnprice dist_0_2 dist_2_7 if city=="`c'", r
    pex ex9_4_`=lower("`c'")'
}

use `work', clear
keep if city=="Vienna"
keep if date=="2017-NOV-weekday"
keep if stars>=3 & stars<=4
tabulate accommodation_type stars
quietly levelsof accommodation_type, local(types)
foreach a of local types {
    quietly levelsof stars if accommodation_type == "`a'", local(stars)
    foreach s of local stars {
        quietly count if accommodation_type == "`a'" & stars == `s'
        pnum ex9_4_types n_`a'_`=10*`s'' r(N)
    }
}
regress lnprice dist_0_2 dist_2_7 if accommodation_type=="Hotel"
pex ex9_4_hotel
regress lnprice dist_0_2 dist_2_7 if accommodation_type=="Apartment"
pex ex9_4_apartment

parity_close
