* CORE Doing Economics, Project 5 -- Lorenz curves and Gini coefficients (ch05.do).
clear all
do ce_setup.do
parity_open ch05

* 5.1 GCIP deciles: d1-d10 the decile mean incomes
import excel using "$ce/GCIPrawdata.xlsx", cellrange(A3) firstrow clear
rename (Decile*Income) (d*)
rename (MeanIncome) (mean_inc)
* cumulative shares for China 1980, US 1980, US 2014, China 2014
gen double cum = 0
local k = 0
foreach c in "China 1980" "United States 1980" "United States 2014" "China 2014" {
    local yr = word("`c'", wordcount("`c'"))
    local cn = trim(subinstr("`c'", "`yr'", "", 1))
    quietly summarize mean_inc if Country == "`cn'" & Year == `yr'
    scalar tot = 10*r(mean)
    scalar cs = 0
    forvalues j = 1/10 {
        quietly summarize d`j' if Country == "`cn'" & Year == `yr'
        scalar cs = cs + r(mean)
        local ++k
        file write pfile "sec5_1_lorenz,s`k'," %21.0g (cs/tot) ",0" _n
    }
}
* the plug-in Gini (as ineqdeco): sum over ordered pairs |di - dj| / (2 n^2 mean)
gen double sad = 0
forvalues i = 1/10 {
    forvalues j = 1/10 {
        quietly replace sad = sad + abs(d`i' - d`j')
    }
}
egen double dmean = rowmean(d1-d10)
gen double gini = sad/(2*100*dmean)
local k = 0
foreach c in "China 1980" "United States 1980" "United States 2014" "China 2014" {
    local yr = word("`c'", wordcount("`c'"))
    local cn = trim(subinstr("`c'", "`yr'", "", 1))
    quietly summarize gini if Country == "`cn'" & Year == `yr'
    local ++k
    file write pfile "sec5_1_gini,g`k'," %21.0g (r(mean)) ",0" _n
    file write pfile "sec5_1_gini_sp,g`k'," %21.0g (r(mean)) ",0" _n
}
summarize gini, detail
scalar n = r(N)
scalar mu = r(mean)
scalar sd = r(sd)
scalar mn = r(min)
scalar mx = r(max)
pq7 gini 0.25
scalar q25 = r(q)
pq7 gini 0.5
scalar q50 = r(q)
pq7 gini 0.75
pnum sec5_1_gini_describe count n mean mu std sd min mn q25 q25 q50 q50 q75 r(q) max mx
count if gini < 0.2
scalar lo = r(N)
count if gini > 0.73
pnum sec5_1_gini_extremes below_0_2 lo above_0_73 r(N)

* 5.2 essential medicines
import delimited using "$ce/MDG_0000000010,WHS6_101.csv", rowrange(3) varnames(nonames) asdouble clear
rename (v1 v2 v3) (country private_access public_access)
count
scalar n = r(N)
count if public_access == 100
scalar p100 = r(N)
count if public_access == 0
scalar p0 = r(N)
summarize public_access
scalar mpub = r(mean)
summarize private_access
pnum sec5_2_medicines N n public_100 p100 public_0 p0 mean_public mpub mean_private r(mean)

* girls' share of primary pupils, 2010 minus 1980
import delimited using "$ce/gender-gap-in-primary-education.csv", varnames(1) asdouble clear
rename primaryeducationpupilsfemale pfe
keep if inlist(entity, "Albania", "China", "France", "India", "Norway") | ///
    inlist(entity, "South Korea", "Switzerland", "United Arab Emirates", "United Kingdom", "Zambia")
keep if inlist(year, 1980, 2010)
keep entity year pfe
reshape wide pfe, i(entity) j(year)
sort entity
forvalues i = 1/`=_N' {
    file write pfile "sec5_2_gender_gap,d`i'," %21.0g (pfe2010[`i'] - pfe1980[`i']) ",0" _n
}

parity_close
