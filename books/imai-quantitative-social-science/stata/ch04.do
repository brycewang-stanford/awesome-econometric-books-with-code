* Imai, Quantitative Social Science, Chapter 4 -- prediction (ch04.do).
clear all
do qss_setup.do
parity_open ch04

* 4.1.3 poll predictions: the mean of the latest polls in each state, states
* in the order they first appear in polls08 (that of pres08)
qssimport PREDICTION polls08.csv
gen long order = _n
bysort state (order): gen long first = order[1]
gen double margin = obama - mccain
gen double days = date("2008-11-04", "YMD") - date(middate, "YMD")
bysort state: egen double mind = min(days)
keep if days == mind
collapse (mean) margin (first) first, by(state)
sort first
forvalues j = 1/51 {
    pnum sec4_1_poll_pred s`j' margin[`j']
}
rename margin pred
tempfile pred
save `pred'
qssimport PREDICTION pres08.csv
gen double margin = obama - mccain
merge 1:1 state using `pred', nogenerate
gen double err = margin - pred
gen double err2 = err^2
summarize err
local me = r(mean)
summarize err2
local rmse = sqrt(r(mean))
count if sign(pred) != sign(margin)
local nw = r(N)
summarize ev if margin > 0
local eva = r(sum)
summarize ev if pred > 0
pnum sec4_1_errors mean `me' rmse `rmse' n_wrong `nw' ev_actual `eva' ev_pred r(sum)

qssimport PREDICTION pollsUS08.csv
gen double days = date("2008-11-04", "YMD") - date(middate, "YMD")
forvalues i = 1/90 {
    summarize obama if days <= 90 - `i' + 7 & days > 90 - `i'
    pnum sec4_1_obama_pred d`i' r(mean)
}
forvalues i = 1/90 {
    summarize mccain if days <= 90 - `i' + 7 & days > 90 - `i'
    pnum sec4_1_mccain_pred d`i' r(mean)
}

* 4.2.1-4.2.3 facial competence and vote share
qssimport PREDICTION face.csv
gen double dshare = dvotes/(dvotes + rvotes)
gen double rshare = rvotes/(dvotes + rvotes)
gen double diffshare = dshare - rshare
correlate dcomp diffshare
pnum sec4_2_cor cor r(rho)
regress diffshare dcomp
pex sec4_2_fit
predict double e, resid
gen double e2 = e^2
summarize e2
pnum sec4_2_rmse rmse sqrt(r(mean))

* 4.2.4-4.2.5 merging, regression towards the mean
qssimport PREDICTION pres12.csv
rename obama obama12
keep state obama12
tempfile p12
save `p12'
qssimport PREDICTION pres08.csv
merge 1:1 state using `p12', nogenerate
summarize obama
gen double z08 = (obama - r(mean))/r(sd)
summarize obama12
gen double z12 = (obama12 - r(mean))/r(sd)
regress z12 z08
pnum sec4_2_fit1 slope _b[z08] se_slope _se[z08]
regress z12 z08, noconstant
pex sec4_2_fit1_noint
gen double up = z12 > z08
pq7 z08 0.25
summarize up if z08 <= r(q)
local bottom = r(mean)
pq7 z08 0.75
summarize up if z08 >= r(q)
pnum sec4_2_towards bottom `bottom' top r(mean)

* 4.2.6 model fit: Florida
import delimited using "$qss/PREDICTION/florida.csv", varnames(1) case(preserve) asdouble clear
regress Buchanan00 Perot96
pex sec4_2_fit2
local r2 = e(r2)
predict double e, resid
gen double e2 = e^2
summarize Buchanan00
local tss = r(Var)*(r(N) - 1)
summarize e2
pnum sec4_2_r2 by_hand (`tss'-r(sum))/`tss' r2 `r2'
regress Buchanan00 Perot96 if county != "PalmBeach"
pex sec4_2_fit3
pnum sec4_2_r2_nopb r2 e(r2)

* 4.3.1 women politicians
qssimport PREDICTION women.csv
foreach v in female water irrigation {
    forvalues r = 0/1 {
        summarize `v' if reserved == `r'
        local `v'`r' = r(mean)
    }
}
pnum sec4_3_women female_res `female1' female_unres `female0' water `water1'-`water0' irrigation `irrigation1'-`irrigation0'
regress water reserved
pex sec4_3_water
regress irrigation reserved
pex sec4_3_irrigation

* 4.3.2 regression with multiple predictors
qssimport PREDICTION social.csv
encode messages, gen(msg)
regress primary2006 i.msg
pex sec4_3_messages
local r2 = e(r2)
local r2a = e(r2_a)
lincom 4.msg - 2.msg
plc sec4_3_neighbors
margins msg
matrix M = r(b)
forvalues j = 1/4 {
    pnum sec4_3_predict m`j' M[1,`j']
}
regress primary2006 ibn.msg, noconstant
pex sec4_3_noint
pnum sec4_3_adjr2 r2 `r2' adj_r2 `r2a'

* 4.3.3 heterogeneous treatment effects
foreach v in 1 0 {
    summarize primary2006 if primary2004 == `v' & messages == "Neighbors"
    local n = r(mean)
    summarize primary2006 if primary2004 == `v' & messages == "Control"
    local ate`v' = `n' - r(mean)
}
pnum sec4_3_ate_groups voter `ate1' nonvoter `ate0' diff `ate1'-`ate0'
keep if inlist(messages, "Control", "Neighbors")
gen double neighbors = messages == "Neighbors"
gen double age = 2006 - yearofbirth
gen double p04_n = primary2004*neighbors
gen double age_n = age*neighbors
gen double age2 = age^2
gen double age2_n = age2*neighbors
regress primary2006 primary2004 neighbors p04_n
pex sec4_3_fit_int
summarize age
local mn = r(min)
local mx = r(max)
local mean = r(mean)
pq7 age 0.25
local q1 = r(q)
pq7 age 0.5
local md = r(q)
pq7 age 0.75
pnum sec4_3_age_summary min `mn' q1 `q1' med `md' mean `mean' q3 r(q) max `mx'
regress primary2006 age neighbors age_n
pex sec4_3_fit_age
foreach a in 25 45 65 85 {
    lincom neighbors + `a'*age_n
    file write pfile "sec4_3_ate_age,a`a'," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
}
regress primary2006 age age2 neighbors age_n age2_n
pex sec4_3_fit_age2
forvalues a = 25/85 {
    pnum sec4_3_ate_age2 a`=`a'-24' _b[neighbors]+_b[age_n]*`a'+_b[age2_n]*`a'^2
}

* 4.3.4 regression discontinuity: wealth of British MPs
qssimport PREDICTION MPs.csv
foreach p in labour tory {
    summarize margin if party == "`p'"
    local min_`p' = r(min)
    local max_`p' = r(max)
}
regress lnnet margin if party == "labour" & margin < 0
pex sec4_3_labour1
local y1 = _b[_cons] + _b[margin]*`min_labour'
local y2 = _b[_cons]
regress lnnet margin if party == "labour" & margin > 0
pex sec4_3_labour2
local y3 = _b[_cons]
local y4 = _b[_cons] + _b[margin]*`max_labour'
regress lnnet margin if party == "tory" & margin < 0
pex sec4_3_tory1
local y5 = _b[_cons] + _b[margin]*`min_tory'
local y6 = _b[_cons]
regress lnnet margin if party == "tory" & margin > 0
pex sec4_3_tory2
local y7 = _b[_cons]
local y8 = _b[_cons] + _b[margin]*`max_tory'
forvalues j = 1/8 {
    pnum sec4_3_rd_ends y`j' `y`j''
}
pnum sec4_3_rd_effect tory_MP exp(`y7') tory_nonMP exp(`y6') effect exp(`y7')-exp(`y6')
regress marginpre margin if party == "tory" & margin < 0
pex sec4_3_tory3
local c3 = _b[_cons]
regress marginpre margin if party == "tory" & margin > 0
pex sec4_3_tory4
pnum sec4_3_placebo diff _b[_cons]-`c3'

parity_close
