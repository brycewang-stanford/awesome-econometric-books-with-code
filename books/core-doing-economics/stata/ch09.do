* CORE Doing Economics, Project 9 -- credit-excluded households (ch09.do).
clear all
do ce_setup.do
parity_open ch09

import excel using "$ce/doing-economics-working-in-excel-project-9-datafile.xlsx", ///
    sheet("All households") firstrow clear

* 9.1 region by location (row shares), gender, applying by refusal
tabulate region rural, matcell(M)
mata: M = st_matrix("M"); st_matrix("M", M :/ rowsum(M))
pmat sec9_1_region_rural M p
tabulate gender, matcell(M)
mata: M = st_matrix("M"); st_matrix("M", M :/ colsum(M))
pmat sec9_1_gender M p
tabulate did_not_apply loan_rejected, matcell(M)
pmat sec9_1_apply_reject M n

drop if loan_rejected == "Yes" & did_not_apply == "Did not apply"
gen hh_status = "not applied"
replace hh_status = "successful" if did_not_apply == "Applied" & loan_rejected == "No"
replace hh_status = "denied" if did_not_apply == "Applied" & loan_rejected == "Yes"
gen byte discouraged = reason_not_apply1 == "Believe Would Be Refused" | ///
    reason_not_apply2 == "Believe Would Be Refused"
gen byte constrained = 0
foreach r in 1 2 {
    replace constrained = 1 if !inlist(reason_not_apply`r', "", "Have Adequate Farm", "Other (Specify)")
}
count
scalar sc_N = r(N)
count if hh_status == "denied"
scalar sc_den = r(N)
count if hh_status == "not applied"
scalar sc_nap = r(N)
count if hh_status == "successful"
scalar sc_suc = r(N)
count if discouraged
scalar sc_dis = r(N)
count if constrained
scalar sc_con = r(N)
count if discouraged & constrained
pnum sec9_1_status N sc_N denied sc_den not_applied sc_nap successful sc_suc discouraged sc_dis constrained sc_con both r(N)

foreach v in hhsize max_education {
    pcol sec9_1_means mean `v', by(hh_status) prefix(`v'_)
}
foreach v in hhsize working_age_adults {
    pcol sec9_1_means mean `v', by(hh_status rural) prefix(`v'_sr_)
}
tabulate rural hh_status, matcell(M)
pmat sec9_1_rural_status M n

* successful vs denied, Welch
foreach v in age max_education number_assets hhsize young_children working_age_adults {
    ttest `v' if inlist(hh_status, "successful", "denied"), by(hh_status) unequal reverse
    ptt sec9_1_ttest_`v'
}

* 9.2 loan terms
import excel using "$ce/doing-economics-working-in-excel-project-9-datafile.xlsx", ///
    sheet("Got loan") firstrow clear
gen byte bad = loan_startyear < 500 | loan_endyear < 500
replace loan_startyear = . if bad
replace loan_endyear = . if bad
replace loan_endmonth = "September" if loan_endmonth == "Pagume"
gen start = date("1 " + loan_startmonth + " " + string(loan_startyear), "DMY")
gen end = date("1 " + loan_endmonth + " " + string(loan_endyear), "DMY")
gen double length = abs(end - start)
gen long_term = cond(length > 365 & !missing(length), 1, cond(length < 365, 0, .))
summarize length
scalar sc_n = r(N)
scalar sc_m = r(mean)
count if long_term == 1
scalar sc_lt = r(N)
count if long_term == 0
pnum sec9_2_length N sc_n mean sc_m long sc_lt short r(N)

gen double interest_rate = loan_interest/loan_amount
summarize interest_rate
scalar sc_n = r(N)
scalar sc_mu = r(mean)
scalar sc_sd = r(sd)
scalar sc_mn = r(min)
scalar sc_mx = r(max)
pq7 interest_rate 0.25
scalar sc_q25 = r(q)
pq7 interest_rate 0.5
scalar sc_q50 = r(q)
pq7 interest_rate 0.75
scalar sc_q75 = r(q)
count if interest_rate == 0
pnum sec9_2_rate count sc_n mean sc_mu std sc_sd min sc_mn q25 sc_q25 q50 sc_q50 q75 sc_q75 max sc_mx pct_zero 100*r(N)/sc_n
keep if interest_rate < 200
foreach st in mean sd min max median count {
    local p = cond("`st'" == "sd", "std", "`st'")
    pcol sec9_2_rate_by_term `st' interest_rate, by(long_term) prefix(`p'_)
}
pwcorr age max_education number_assets hhsize young_children working_age_adults interest_rate
matrix C = r(C)
matrix C = C[1..., 7]
pmat sec9_2_corr C r

tabulate borrowed_from rural, matcell(M)
mata: M = st_matrix("M"); st_matrix("M", M :/ colsum(M))
pmat sec9_2_lender_share M p
gen double zero = interest_rate == 0
gen double female = gender == "Female"
pcol sec9_2_lender_length mean length, by(borrowed_from rural)
pcol sec9_2_lender_zero mean zero, by(borrowed_from rural)
pcol sec9_2_lender_female mean female, by(borrowed_from rural)

parity_close
