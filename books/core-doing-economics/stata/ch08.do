* CORE Doing Economics, Project 8 -- life satisfaction and unemployment (ch08.do).
clear all
do ce_setup.do
parity_open ch08

tempfile all
forvalues i = 1/4 {
    import excel using "$ce/doing-economics-datafile-working-in-excel-project-8.xlsx", ///
        sheet("Wave `i'") firstrow allstring clear
    if `i' > 1 append using `all'
    save `all', replace
}
foreach v of varlist _all {
    replace `v' = "" if `v' == ".a"
}

* 8.1 recodes
replace A170 = "10" if A170 == "Satisfied"
replace A170 = "1" if A170 == "Dissatisfied"
replace X011_01 = "0" if X011_01 == "No children"
foreach v in C036 C037 C038 C039 C041 {
    replace `v' = cond(`v' == "Strongly disagree", "1", cond(`v' == "Disagree", "2", ///
        cond(`v' == "Neither agree nor disagree", "3", cond(`v' == "Agree", "4", ///
        cond(`v' == "Strongly agree", "5", `v')))))
}
replace A009 = cond(A009 == "Very poor", "1", cond(A009 == "Poor", "2", cond(A009 == "Fair", "3", ///
    cond(A009 == "Good", "4", cond(A009 == "Very good", "5", A009)))))
gen X025A_num = substr(X025A, 1, strpos(X025A, " : ") - 1) if X025A != ""
destring A170 X011_01 C036 C037 C038 C039 C041 A009 X025A_num X003 X047D, replace

* drops
drop if missing(X003) | missing(A170) | X028 == "" | X007 == "" | X001 == ""
egen nmiss = rowmiss(C036 C037 C038 C039 C041 X047D)
drop if nmiss > 0 & !inlist(S002EVS, "1981-1984", "1990-1993")
drop if (missing(X011_01) | X025A == "") & S002EVS == "2008-2010"
drop if missing(A009) & S002EVS != "1999-2001"
egen double work_ethic = rowmean(C036 C037 C038 C039 C041)
* income percentile: ECDF within wave 3 and wave 4, x100, rounded to 0.1 (halves to even)
gen double inc_percentile = .
foreach w in "1999-2001" "2008-2010" {
    count if S002EVS == "`w'" & !missing(X047D)
    local n = r(N)
    * observations at or below each value
    sort S002EVS X047D
    gen double cumn = .
    by S002EVS: replace cumn = sum(!missing(X047D)) if S002EVS == "`w'"
    bysort S002EVS X047D: replace cumn = cumn[_N] if S002EVS == "`w'" & !missing(X047D)
    gen double v = (cumn/`n')*100*10 if S002EVS == "`w'" & !missing(X047D)
    gen double r = round(v)
    replace r = r - 1 if v - floor(v) == 0.5 & mod(r, 2) == 1
    replace inc_percentile = r/10 if S002EVS == "`w'" & !missing(X047D)
    drop cumn v r
}
pcol sec8_1_sample count A170, by(S002EVS) prefix(n)
tempfile clean
save `clean'

* 8.2 wave 4
keep if S002EVS == "2008-2010"
preserve
contract S003 X028
bysort S003: egen tot = total(_freq)
sort S003 X028
forvalues i = 1/`=_N' {
    file write pfile "sec8_2_employment,s`i'," %21.0g (100*_freq[`i']/tot[`i']) ",0" _n
}
restore
foreach v in A009 A170 work_ethic X003 X025A_num X011_01 {
    pcol sec8_2_by_gender mean `v', by(X001) prefix(mean_`v'_)
    pcol sec8_2_by_gender sd `v', by(X001) prefix(std_`v'_)
}
gen byte gender = X001 != "Male"
gen employment = cond(X028 == "Full time", 1, cond(X028 == "Unemployed", 0, .))
pwcorr X003 X025A_num employment gender A009 X047D X011_01 inc_percentile A170 work_ethic
matrix C = r(C)
pmat sec8_2_corr C r

* D1, D2 by country, and their correlation with work ethic
preserve
bysort S003: egen double ethic = mean(work_ethic)
keep if inlist(X028, "Full time", "Retired", "Unemployed")
gen st = cond(X028 == "Full time", "F", cond(X028 == "Retired", "R", "U"))
collapse (mean) m = A170 (first) ethic, by(S003 st)
reshape wide m, i(S003 ethic) j(st) string
gen double D1 = mF - mU
gen double D2 = mF - mR
sort S003
local k = 0
forvalues i = 1/`=_N' {
    if missing(D1[`i']) continue
    local ++k
    file write pfile "sec8_2_D1,d`k'," %21.0g (D1[`i']) ",0" _n
}
local k = 0
forvalues i = 1/`=_N' {
    if missing(D2[`i']) continue
    local ++k
    file write pfile "sec8_2_D2,d`k'," %21.0g (D2[`i']) ",0" _n
}
correlate D1 ethic
scalar r1 = r(rho)
correlate D2 ethic
pnum sec8_2_corr_ethic D1 r1 D2 r(rho)
restore

* standard errors in Great Britain, Spain, Turkey
preserve
keep if inlist(X028, "Full time", "Retired", "Unemployed") & inlist(S003, "Great Britain", "Spain", "Turkey")
gen st = cond(X028 == "Full time", "F", cond(X028 == "Retired", "R", "U"))
collapse (sd) sd = A170 (count) n = A170, by(S003 st)
gen double se = sd/sqrt(n)
keep S003 st se
reshape wide se, i(S003) j(st) string
sort S003
local k = 0
forvalues i = 1/`=_N' {
    foreach v in seF seR seU {
        local ++k
        file write pfile "sec8_2_se,se`k'," %21.0g (`v'[`i']) ",0" _n
    }
    local ++k
    file write pfile "sec8_2_se,se`k'," %21.0g (sqrt(seF[`i']^2 + seU[`i']^2)) ",0" _n
    local ++k
    file write pfile "sec8_2_se,se`k'," %21.0g (sqrt(seF[`i']^2 + seR[`i']^2)) ",0" _n
}
restore

* Turkey: full time vs unemployed
gen byte unemployed = X028 == "Unemployed"
ttest A170 if S003 == "Turkey" & inlist(X028, "Full time", "Unemployed"), by(unemployed) unequal
ptt sec8_2_ttest_turkey

* average life satisfaction by wave and country
use `clean', clear
pcol sec8_2_lifesat mean A170, by(S002EVS S003)

parity_close
