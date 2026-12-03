* Imai, Quantitative Social Science, Chapter 3 -- measurement (ch03.do).
clear all
do qss_setup.do
parity_open ch03

* 3.1 civilian victimization in Afghanistan
qssimport MEASUREMENT afghan.csv
psumr sec3_1_summary age educyears employed
* a missing answer is its own category, last (R's exclude = NULL): Stata sorts
* the empty string first, so it is renamed
gen income2 = cond(income == "", "~NA", income)
ptab sec3_1_income income2
ptab sec3_1_harm violentexpisaf violentexptaliban

* 3.2 missing data
count if income == ""
local nm = r(N)
gen byte anymiss = 0
foreach v of varlist province-listresponse {
    quietly replace anymiss = 1 if missing(`v')
}
count if !anymiss
local nl = r(N)
pnum sec3_2_missing n_missing `nm' share `nm'/_N n_listwise `nl' n_income _N-`nm'
ptab sec3_2_harm_na violentexpisaf violentexptaliban, missing

* 3.3 univariate distributions
ptab sec3_3_isaf violentexpisaf, missing
ptab sec3_3_taliban violentexptaliban, missing
pq7 educyears 0.5
pnum sec3_3_median_educ median r(q)

* 3.4 survey sampling: province shares, nonresponse, list experiment
pgm sec3_4_taliban violentexptaliban province
pgm sec3_4_isaf violentexpisaf province
gen double na_taliban = missing(violentexptaliban)
gen double na_isaf = missing(violentexpisaf)
pgm sec3_4_na_taliban na_taliban province
pgm sec3_4_na_isaf na_isaf province
gen double isaf = listgroup == "ISAF" if inlist(listgroup, "ISAF", "control")
ttest listresponse, by(isaf) reverse
pnum sec3_4_list diff r(t)*r(se)
ptab sec3_4_list_table listresponse listgroup

* 3.5 political polarization: party medians by Congress
qssimport MEASUREMENT congress.csv
forvalues c = 80/112 {
    local j = `c' - 79
    pq7 dwnom1 0.5 if party == "Democrat" & congress == `c'
    local dem`j' = r(q)
    pnum sec3_5_dem_median c`j' r(q)
}
forvalues c = 80/112 {
    local j = `c' - 79
    pq7 dwnom1 0.5 if party == "Republican" & congress == `c'
    local rep`j' = r(q)
    pnum sec3_5_rep_median c`j' r(q)
}

* 3.7.3 k-means from the first k legislators
foreach c in 80 112 {
    foreach k in 2 4 {
        preserve
        keep if congress == `c'
        cluster kmeans dwnom1 dwnom2, k(`k') start(firstk) name(g)
        local terms
        forvalues j = 1/`k' {
            summarize dwnom1 if g == `j'
            local terms `terms' c`j'_1 r(mean) n`j' r(N)
            local m1 = r(mean)
            local n = r(N)
            summarize dwnom2 if g == `j'
            pnum sec3_7_k`c'_`k' c`j'_1 `m1' c`j'_2 r(mean) n`j' `n'
        }
        restore
    }
}

* 3.6 correlation of inequality with the partisan gap
qssimport MEASUREMENT USGini.csv
keep if mod(_n, 2) == 0
gen double gap = .
forvalues j = 1/33 {
    replace gap = `rep`j'' - `dem`j'' in `j'
}
correlate gini gap
pnum sec3_6_cor cor r(rho)

parity_close
