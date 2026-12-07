// State populations sizes
// -----------------------
// kkstata@web.de

version 19.5
use communities, clear

collapse (sum) kmsq n n_male n_female , by(state_name)
ren kmsq area
rename n pop_total
ren n_male pop_male
ren n_female pop_female 
generate pop_dens = pop_total/area

label variable state_name "State (name)"
label variable area "Area in km^2"
label variable pop_total "Population"
label variable pop_male "Population (male)"
label variable pop_female "Population (female)"
label variable pop_dens "Population density"
label data "Population 2020"

format %8.0f area-pop_dens

// Popst1
// ------

save popst1, replace
export excel using popst1.xls, replace firstrow(varlabels)  ///
  sheet("Absolute")

preserve
drop pop_dens
foreach var of varlist area pop_* {
	summarize `var', meanonly
	replace `var' = round(`var'/r(sum) * 100,1)
}

export excel using popst1.xls, sheetreplace firstrow(varlabels)  ///
  sheet("Percent")
restore

export sasxport8 popst1.v8xpt, replace 

preserve
replace pop_total = . in 2
outsheet using popst1.raw, comma replace noquote nonames
restore

// Popst2
// ------

outsheet using popst2.raw, comma replace noquote

// Popst3
// ------

tempfile x
outfile using `x', replace noquote
filefilter `x' popst3.raw, replace ///
  from("Baden-Württemberg")  ///
  to("Baden-Württemberg \r")

// Popst4
// ------

replace state_name = "Mecklenburg Vorpommern"  ///
  if state_name == "Mecklenburg-Vorpommern"

outfile using popst4.raw, replace noquote

// Popst5
// ------

replace state_name = "Mecklenburg-Vorpommern"  ///
  if state_name == "Mecklenburg Vorpommern"

outsheet using popst5.raw, replace noquote nonames

file open popst5 using popst5kkh.dct, replace write text
file write popst5  ///
  "dictionary using popst5.raw { " _n ///
	  "  str22 state" _n       ///
	  "  area" _n        ///
	  "  pop_total" _n   ///
	  "  pop_male" _n    ///
	  "  pop_female" _n  ///
	  "  pop_dens" _n    ///
	" }" _n
file close popst5


// Popst6
// ------

file open popst6 using popst6.raw, replace write text
forv i = 1/`=_N' {
	file write popst6          ///
	  %22s (state[`i'])        ///
	  %5.0f (area[`i'])        ///
	  %8.0f (pop_total[`i'])   ///
	  %7.0f (pop_male[`i'])    ///
	  %7.0f (pop_female[`i'])  ///
	  %4.0f (pop_dens[`i'])  _n
	 } 
file close popst6

file open popst6 using popst6kkh.dct, replace write text
file write popst6  ///
  `"dictionary using popst6.raw { "' _n ///
  `"  _column(1)  str22 state %22s "State (name)"   "'      _n  ///
  `"  _column(23) area         %5f "Area in km^2"   "'      _n  ///
  `"  _column(28) pop_total    %8f "Total Population"   "'  _n  ///
  `"  _column(36) pop_male     %7f "Male Population"    "'  _n  ///
  `"  _column(43) pop_female   %7f "Female Population"  "'  _n  ///
  `"  _column(50) pop_dens     %4f "Population Density" "'  _n  ///
  `"}"' _n
file close popst6


exit

