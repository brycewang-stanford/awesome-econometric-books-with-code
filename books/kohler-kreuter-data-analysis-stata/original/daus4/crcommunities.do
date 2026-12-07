version 19.5
import delimited id name n n_male n_female ///
  using ../texfiles/dof/downloaded_data/12411-01-01-5.csv, ///
  clear delim(";") rowrange(9)

keep if strlen(id) == 8 | strpos(name, "kreisfrei") > 0 | strpos(name, "Stadtkreis") | inlist(id,"02","11")

destring n n_*, replace force
drop if mi(n)

replace name = strtrim(name)
replace id = strtrim(id)

tempfile f1
save `f1'


import delimited date id name kmsq ///
  using ../texfiles/dof/downloaded_data/11111-01-01-5.csv, ///
  clear delim(";") rowrange(7)


keep if strlen(id) == 8 | strpos(name, "kreisfrei") > 0 | strpos(name, "Stadtkreis") | inlist(id,"02","11")

destring kmsq, replace dpcomma force

drop if mi(kmsq)

replace id = strtrim(id)
replace name = strtrim(name)

drop date

merge 1:1 id using `f1', keep(3) nogen

gen popdens = n/kmsq

gen state_name = "Schleswig-Holstein" if substr(id,1,2)=="01"
replace state_name = "Hamburg" if substr(id,1,2)=="02"
replace state_name = "Niedersachsen" if substr(id,1,2)=="03"
replace state_name = "Bremen" if substr(id,1,2)=="04"
replace state_name = "Nordrhein-Westfalen" if substr(id,1,2)=="05"
replace state_name = "Hessen" if substr(id,1,2)=="06"
replace state_name = "Rheinland-Pfalz" if substr(id,1,2)=="07"
replace state_name = "Baden-Württemberg" if substr(id,1,2)=="08"
replace state_name = "Bayern" if substr(id,1,2)=="09"
replace state_name = "Saarland" if substr(id,1,2)=="10"
replace state_name = "Berlin" if substr(id,1,2)=="11"
replace state_name = "Brandenburg" if substr(id,1,2)=="12"
replace state_name = "Mecklenburg-Vorpommern" if substr(id,1,2)=="13"
replace state_name = "Sachsen" if substr(id,1,2)=="14"
replace state_name = "Sachsen-Anhalt" if substr(id,1,2)=="15"
replace state_name = "Thüringen" if substr(id,1,2)=="16"

label data "German communities 2023"
label variable id "Community ID"
label variable name "Name of community"
label variable kmsq "Area (in km^2 as of 2021)"
label variable n "Population"
label variable n_male "Male population"
label variable n_female "Female population"
label variable popdens "Population density (per km^2)"
label variable state_name "State"

save communities.dta, replace



