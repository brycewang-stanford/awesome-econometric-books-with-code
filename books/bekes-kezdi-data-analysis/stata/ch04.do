* Békés and Kézdi, Chapter 4 -- management quality and firm size (ch04.do).
* After the authors' ch04-wms-management-size.do.
clear all
do bk_setup.do
parity_open ch04

use "$bk/wms_da_textbook.dta", clear
keep if country=="Mexico"
keep if wave==2013
keep if emp_firm>=100
keep if emp_firm<=5000
pnum ex4_1_n N _N
summarize emp_firm, d
pstat ex4_1_emp emp_firm, s(N mean sd min p1 p5 p10 p25 p50 p75 p90 p95 p99 max skewness kurtosis)
tabstat management emp_firm, s(min max mean median sd n) col(s)
foreach v in management emp_firm {
    quietly summarize `v', detail
    pnum ex4_1_tabstat min_`v' r(min) max_`v' r(max) mean_`v' r(mean) p50_`v' r(p50) sd_`v' r(sd) N_`v' r(N)
}
generate lnemp = ln(emp_firm)

generate emp3bins = 1 if emp_firm<200
replace emp3bins = 2 if emp_firm>=200 & emp_firm<1000
replace emp3bins = 3 if emp_firm>=1000
tabstat emp_firm, by(emp3bins) s(min max n)
pstat ex4_2_emp3 emp_firm, s(min max p50 N) by(emp3bins)
foreach item in lean1 perf2 {
    tabulate `item' emp3bins, col nofre
    quietly levelsof `item', local(rows)
    foreach r of local rows {
        forvalues c = 1/3 {
            quietly count if emp3bins == `c'
            local n = r(N)
            quietly count if emp3bins == `c' & `item' == `r'
            pnum ex4_2_`item' s`r'_b`c' r(N)/`n'
        }
    }
}
egen emp10bins = cut(emp_firm), group(10)
tabstat emp_firm, s(min max median n) by(emp10bins)
pstat ex4_2_emp10 emp_firm, s(min max p50 N) by(emp10bins)
pstat ex4_2_mean3 management, s(mean) by(emp3bins)
pstat ex4_2_mean10 management, s(mean) by(emp10bins)

corr management emp_firm
pnum ex4_3_corr r r(rho)
generate industry_broad = ""
replace industry_broad = "food_drinks_tobacco" if sic<=21
replace industry_broad = "textile_apparel_leather_etc" if sic==22 | sic==23 | sic==31
replace industry_broad = "wood_furniture_paper" if sic>=24 & sic<=27
replace industry_broad = "chemicals_etc" if sic>=28 & sic<=30
replace industry_broad = "materials_metals" if sic>=32 & sic<35
replace industry_broad = "electronics, equipment, machinery" if sic>=35 & sic<37
replace industry_broad = "auto" if sic==37
replace industry_broad = "other" if sic>=38
tabulate industry_broad, mis
sort industry_broad
by industry_broad: corr management emp_firm
egen ind = group(industry_broad), missing
quietly summarize ind
forvalues i = 1/`r(max)' {
    quietly corr management emp_firm if ind == `i'
    pnum ex4_3_corr_ind r_`i' r(rho)
}
tabulate industry_broad, mis sum(management)
pstat ex4_3_mgmt_ind management, s(mean sd N) by(ind)

parity_close
