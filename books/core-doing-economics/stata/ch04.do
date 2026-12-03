* CORE Doing Economics, Project 4 -- measuring wellbeing (ch04.do).
clear all
do ce_setup.do
parity_open ch04

* 4.1 GDP components (columns D-BA are 1970-2019)
import excel using "$ce/Download-GDPconstant-USD-all.xlsx", cellrange(A4) clear
rename (A B C) (id country indicator)
rename (D-BA) (y#), addnumber(1970)
preserve
keep if indicator == "Final consumption expenditure"
egen nyears = rownonmiss(y*)
collapse (sum) nyears, by(country)
summarize nyears
scalar maxy = r(max)
count if nyears == maxy
pnum sec4_1_full_years max_years maxy countries r(N)
restore
keep country indicator y2015
gen ind = ""
replace ind = "final" if indicator == "Final consumption expenditure"
replace ind = "capital" if indicator == "Gross capital formation"
replace ind = "imports" if indicator == "Imports of goods and services"
replace ind = "exports" if indicator == "Exports of goods and services"
keep if ind != ""
drop indicator
reshape wide y2015, i(country) j(ind) string
gen double net = y2015exports - y2015imports
gen double tot = y2015capital + y2015final + net
keep if inlist(country, "Albania", "Brazil", "China", "Germany", "India", "Japan") | ///
    inlist(country, "Russian Federation", "Ukraine", "United States")
sort country
local k = 0
forvalues i = 1/`=_N' {
    foreach v in y2015capital y2015final net {
        local ++k
        file write pfile "sec4_1_props_2015,p`k'," %21.0g (`v'[`i']/tot[`i']) ",0" _n
    }
}

* 4.2 the HDI recomputed
import excel using "$ce/2020_Statistical_Annex_Table_1.xlsx", cellrange(A9) clear
keep A B C E G I K M O
rename (A B C E G I K M O) (hdi_rank country hdi life_exp exp_yrs mean_yrs gni gni_hdi_rank hdi_rank_2018)
destring hdi_rank hdi life_exp exp_yrs mean_yrs gni gni_hdi_rank hdi_rank_2018, replace force
keep if !missing(hdi_rank) & !missing(hdi_rank_2018)
replace exp_yrs = 18 if exp_yrs > 18
gen double i_health = (life_exp - 20)/(85 - 20)
gen double i_education = (exp_yrs/18 + mean_yrs/15)/2
gen double i_income = (ln(gni) - ln(100))/(ln(75000) - ln(100))
gen double hdi_calc = (i_health*i_education*i_income)^(1/3)
forvalues i = 1/`=_N' {
    file write pfile "sec4_2_hdi_calc,h`i'," %21.0g (hdi_calc[`i']) ",0" _n
}
gen double gap = abs(hdi_calc - hdi)
summarize gap
scalar maxgap = r(max)
summarize hdi_calc
pnum sec4_2_hdi_gap N r(N) max_abs_gap maxgap mean_hdi_calc r(mean)
keep country hdi hdi_rank_2018
tempfile undp
save `undp'

* the World Bank index for 2018
import delimited using "$ce/world_bank_data.csv", varnames(1) clear stringcols(_all)
keep countryname countrycode seriescode yr2018
drop if countrycode == ""
destring yr2018, replace force
gen ind = ""
replace ind = "enrollment" if seriescode == "SE.TER.ENRR"
replace ind = "trained_teachers" if seriescode == "SE.PRM.TCAQ.ZS"
replace ind = "literacy" if seriescode == "SE.ADT.LITR.ZS"
replace ind = "mortality_m" if seriescode == "SP.DYN.AMRT.MA"
replace ind = "mortality_f" if seriescode == "SP.DYN.AMRT.FE"
replace ind = "stunting" if seriescode == "SH.STA.STNT.ZS"
replace ind = "income" if seriescode == "NY.GNP.PCAP.KD"
bysort ind: egen double mn = min(yr2018)
by ind: egen double mx = max(yr2018)
gen double idx = (yr2018 - mn)/(mx - mn)
keep countryname countrycode ind idx
reshape wide idx, i(countrycode countryname) j(ind) string
egen double educ = rowmean(idxenrollment idxliteracy idxtrained_teachers)
egen double health = rowmean(idxmortality_f idxmortality_m idxstunting)
replace health = 1 - health
gen double hdi_own = (educ*health*idxincome)^(1/3)
keep if !missing(hdi_own)
sort countrycode
forvalues i = 1/`=_N' {
    file write pfile "sec4_2_hdi_own,h`i'," %21.0g (hdi_own[`i']) ",0" _n
}
rename countryname country
merge 1:1 country using `undp', keep(match) nogenerate
egen double own_rank = rank(-hdi_own)
gen double rank_diff = hdi_rank_2018 - floor(own_rank)
sort countrycode
forvalues i = 1/`=_N' {
    file write pfile "sec4_2_rank_diff,d`i'," %21.0g (rank_diff[`i']) ",0" _n
}
correlate hdi_own hdi
pnum sec4_2_corr N r(N) r r(rho)

parity_close
