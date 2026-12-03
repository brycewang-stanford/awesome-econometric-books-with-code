* CORE Doing Economics, Project 10 -- banking systems (ch10.do).
clear all
do ce_setup.do
parity_open ch10

import excel using "$ce/GlobalFinancialDevelopmentDatabaseJune2017.xlsx", ///
    sheet("Data - June 2016") firstrow clear
rename (GFDDDI01 GFDDDI02 GFDDAI01 GFDDSI05 SPPOPTOTL) ///
    (private_credit bank_assets bank_accounts risk_weighted_assets pop)

* 10.1 deposits by year and region / income group
pcol sec10_1_region_mean mean bank_assets if Year > 1999 & Year < 2015, by(Year Region)
pcol sec10_1_region_n count bank_assets if Year > 1999 & Year < 2015, by(Year Region)
pcol sec10_1_income_mean mean bank_assets if Year > 1999, by(Year IncomeGroup)
pcol sec10_1_income_n count bank_assets if Year > 1999, by(Year IncomeGroup)

* population-weighted bank accounts, 2004-2014
preserve
keep if Year > 2003 & Year < 2015 & !missing(bank_accounts)
bysort Year Region: egen double tpop = total(pop)
gen double weighted = bank_accounts*pop/tpop
collapse (sum) weighted, by(Year Region)
sort Year Region
forvalues i = 1/`=_N' {
    file write pfile "sec10_1_weighted,w`i'," %21.0g (weighted[`i']) ",0" _n
}
restore

* 2010 winsorised mean by income group
preserve
keep if Year == 2010 & !missing(bank_accounts)
pq7 bank_accounts 0.05
scalar sc_q05 = r(q)
pq7 bank_accounts 0.95
scalar sc_q95 = r(q)
pnum sec10_1_quantiles q05 sc_q05 q95 sc_q95
replace bank_accounts = sc_q05 if bank_accounts < sc_q05
replace bank_accounts = sc_q95 if bank_accounts > sc_q95
pcol sec10_1_winsor mean bank_accounts, by(IncomeGroup)
restore

* 10.2 risk-weighted assets, 2007 vs 2014, region by region
keep if inlist(Year, 2007, 2014)
keep Region Country Year risk_weighted_assets
reshape wide risk_weighted_assets, i(Region Country) j(Year)
levelsof Region, local(regions)
local j = 0
foreach r of local regions {
    local ++j
    quietly count if Region == "`r'" & !missing(risk_weighted_assets2007)
    local n07 = r(N)
    quietly count if Region == "`r'" & !missing(risk_weighted_assets2014)
    local opt = cond(`n07' != r(N), "unequal", "")
    ttest risk_weighted_assets2007 == risk_weighted_assets2014 if Region == "`r'", unpaired `opt'
    ptt sec10_2_ttest_`j'
}

parity_close
