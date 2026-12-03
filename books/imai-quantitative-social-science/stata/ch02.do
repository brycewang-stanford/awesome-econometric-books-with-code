* Imai, Quantitative Social Science, Chapter 2 -- causality (ch02.do).
clear all
do qss_setup.do
parity_open ch02

* 2.1 racial discrimination in the labor market
qssimport CAUSALITY resume.csv
ptab sec2_1_table race call
summarize call
pnum sec2_1_rate all r(mean)
pgm sec2_1_by_race call race

* 2.2.3 racial gaps among female and male names
ttest call if sex == "female", by(race) reverse
ptt sec2_2_female
ttest call if sex == "male", by(race) reverse
ptt sec2_2_male

* 2.2.4-2.2.5 indicator and factor variables
gen double BlackFemale = race == "black" & sex == "female"
summarize BlackFemale
pnum sec2_2_blackfemale share r(mean)
gen type = cond(race == "black", "Black", "White") + cond(sex == "female", "Female", "Male")
pgm sec2_2_type call type
pgm sec2_2_firstname call firstname

* 2.4.2 social pressure and voter turnout
qssimport CAUSALITY social.csv
gen double age = 2006 - yearofbirth
pgm sec2_4_turnout primary2006 messages
summarize primary2006 if messages == "Control"
scalar ctrl = r(mean)
local j = 0
foreach m in "Civic Duty" "Control" "Hawthorne" "Neighbors" {
    local ++j
    summarize primary2006 if messages == "`m'"
    pnum sec2_4_effects e`j' r(mean)-ctrl
}
pgm sec2_4_age age messages
pgm sec2_4_primary2004 primary2004 messages
pgm sec2_4_hhsize hhsize messages

* 2.5.1 minimum wage
qssimport CAUSALITY minwage.csv
gen double NJ = location != "PA"
gen double fullPropAfter = fullafter/(fullafter + partafter)
gen double fullPropBefore = fullbefore/(fullbefore + partbefore)
gen double lowBefore = wagebefore < 5.05
gen double lowAfter = wageafter < 5.05
foreach s in 1 0 {
    foreach t in Before After {
        summarize low`t' if NJ == `s'
        local `t'`s' = r(mean)
    }
}
pnum sec2_5_below nj_before `Before1' nj_after `After1' pa_before `Before0' pa_after `After0'
ttest fullPropAfter, by(NJ) reverse
ptt sec2_5_diff

* 2.5.2 confounding bias
ptab sec2_5_chain_nj chain if NJ == 1
ptab sec2_5_chain_pa chain if NJ == 0
ttest fullPropAfter if chain == "burgerking", by(NJ) reverse
ptt sec2_5_bk
ttest fullPropAfter if chain == "burgerking" & !inlist(location, "shoreNJ", "centralNJ"), by(NJ) reverse
ptt sec2_5_bk_subset

* 2.5.3 difference-in-differences
foreach s in 1 0 {
    summarize fullPropAfter if NJ == `s'
    local a = r(mean)
    summarize fullPropBefore if NJ == `s'
    local d`s' = `a' - r(mean)
}
pnum sec2_5_did NJdiff `d1' PAdiff `d0' did `d1'-`d0'
preserve
gen id = _n
rename (fullPropBefore fullPropAfter) (fullProp0 fullProp1)
reshape long fullProp, i(id) j(after)
gen double NJ_after = NJ*after
regress fullProp NJ after NJ_after, vce(cluster id)
pex sec2_5_did_reg
restore

* 2.6.1 quantiles
foreach s in 1 0 {
    foreach v in fullPropAfter fullPropBefore {
        pq7 `v' 0.5 if NJ == `s'
        local m_`v'_`s' = r(q)
    }
}
local njd = `m_fullPropAfter_1' - `m_fullPropBefore_1'
local pad = `m_fullPropAfter_0' - `m_fullPropBefore_0'
pnum sec2_6_medians cross `m_fullPropAfter_1'-`m_fullPropAfter_0' NJdiff `njd' did `njd'-`pad'
psumr sec2_6_summary wagebefore wageafter if NJ == 1
foreach v in wagebefore wageafter {
    pq7 `v' 0.75 if NJ == 1
    local q3 = r(q)
    pq7 `v' 0.25 if NJ == 1
    local iqr_`v' = `q3' - r(q)
}
pnum sec2_6_iqr before `iqr_wagebefore' after `iqr_wageafter'
foreach v in before after {
    forvalues j = 0/10 {
        pq7 wage`v' `j'/10 if NJ == 1
        pnum sec2_6_deciles_`v' d`=`j'+1' r(q)
    }
}

* 2.6.2 standard deviation
gen double change = fullPropAfter - fullPropBefore
gen double change2 = change^2
summarize change2 if NJ == 1
local rms = sqrt(r(mean))
summarize change if NJ == 1
local mc = r(mean)
summarize fullPropBefore if NJ == 1
local sb = r(sd)
summarize fullPropAfter if NJ == 1
local sa = r(sd)
pnum sec2_6_sd rms `rms' mean `mc' sd_before `sb' sd_after `sa' var_before `sb'^2 var_after `sa'^2

parity_close
