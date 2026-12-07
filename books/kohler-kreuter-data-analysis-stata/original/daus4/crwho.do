// Subset of WHO data
// Source: WHO-API, see https://www.who.int/data/inequality-monitor/data/hidr-api

local base https://datasafe-h5afbhf4gwctabaa.z01.azurefd.net/api

// Select files to be downloaded
// -----------------------------

foreach file in ///
  rep_wb rep_gho_mortality rep_gdl1 rep_gdl2  {
	capture confirm file ../texfiles/dof/downloaded_data/`file'.xlsx
	if _rc copy "`base'/Download/TOP/`file'/data" ../texfiles/dof/downloaded_data/`file'.xlsx, replace
}


// Child and adult literacy
// ------------------------

// Import Data
import excel ../texfiles/dof/downloaded_data/rep_wb.xlsx, firstrow clear // This takes long!
keep if strpos(indicator_name,"Literacy rate, adult")
keep setting iso3 date subgroup estimate
drop if mi(estimate)

// Tweak variable names
ren setting cntry
ren date year
ren estimate literacy

// Make wider
bys cntry year (subgroup): gen id = _n==1
replace id = sum(id)
reshape wide literacy, i(id) j(subgroup, string)

// Housekeeping
drop id
ren literacyMale literacy_m
ren literacyFemale literacy_f
order cntry iso3 year literacy_f literacy_m

// Save for merging
tempfile literacy
save `literacy'

// Health outcomes
// ---------------

// Import Data
import excel ../texfiles/dof/downloaded_data/rep_gho_mortality.xlsx, firstrow clear // This takes long!
keep if inlist(indicator_abbr,"MDG_0000000001","WHOSIS_000001","WHOSIS_000004")
keep setting iso3 date subgroup indicator_name estimate
ren indicator_name indicator
drop if mi(estimate)

// Tweak variable names
ren setting cntry
ren date year
ren estimate b

// Make wider
replace indicator = "mortality" if strpos(indicator,"Adult")
replace indicator = "childmort" if strpos(indicator,"Infant")
replace indicator = "lifeexp" if strpos(indicator,"Life")
bys cntry year subgroup (indicator): gen id = _n==1
replace id = sum(id)
reshape wide b, i(id) j(indicator, string)
ren b* *

// Make even more wider
drop id
bys cntry year (subgroup): gen id = _n==1
replace id = sum(id)
reshape wide childmort mortality  lifeexp  , i(id) j(subgroup, string)

// Housekeeping
ren *Male *_m
ren *Female *_f
drop id
order cntry iso3 year  mortality* lifeexp* childmort*

// Save
tempfile healthoutcomes
save `healthoutcomes'


// Human Development Index
// -----------------------

// Import Data
import excel ../texfiles/dof/downloaded_data/rep_gdl1.xlsx, firstrow clear // Takes long!
keep if inlist(indicator_name,"Human Development Index (HDI)")
keep setting iso3 date setting_average 

// Tweak variable names
ren setting cntry
ren date year
ren setting_average hdi

// Make data wide
bys cntry year: keep if _n==1 
order cntry iso3 year hdi 

// Save
tempfile hdi
save `hdi'


// GNI
// ---

// Import Data
import excel ../texfiles/dof/downloaded_data/rep_gdl2.xlsx, firstrow clear // Takes long!
keep if strpos(indicator_name,"Gross National Income")
keep setting iso3 date setting_average 

// Tweak variable names
ren setting cntry
ren date year
ren setting_average gni

// Make data wide
bys cntry year: keep if _n==1 
order cntry iso3 year gni 

// Save
tempfile gni
save `gni'


// Total health expenditures
// -------------------------
// (from https://apps.who.int/nha/database/ViewData/Indicators/en)

// Import Data
import excel "../texfiles/dof/downloaded_data/NHA indicators.xlsx", firstrow clear cellrange(A2)
ren A cntry
drop B C
ren (Value-Y) (hexp#), addnumber(2000)
reshape long hexp, i(cntry) j(year)

destring hexp, force replace

// Save
tempfile expenditures
save `expenditures'


// Merge them all
// --------------
use `literacy'
merge 1:1 cntry year using `healthoutcomes', nogen
merge 1:1 cntry year using `expenditures', nogen
merge 1:1 cntry year using `hdi', nogen
merge 1:1 cntry year using `gni', nogen

// Housekeeping
label variable cntry "Country"
label variable iso3 "Country"
label variable year "Year"
label variable literacy_f "Female literacy rate (in %)"
label variable literacy_m "Male literacy rate (in %)"
label variable mortality_f "Female mortality (per 1.000)"
label variable mortality_m "Male mortality (per 1000)"
label variable lifeexp_f "Life expectation at year of birth (females)"
label variable lifeexp_m "Life expectation at year of birth (males)"
label variable childmort_f "Infant mortality (females)"
label variable childmort_m "Infant mortality (males)"
label variable hdi "Human Development Index"
label variable gni "Gross national income (per capita in 1000 USD)"
label variable hexp "Health expenditures (in % of GDP)"

order cntry iso year hdi gni hexp literacy* mortality* childmort* lifeexp*

// Save
compress
save who, replace
exit





