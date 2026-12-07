// Longitudinal Data for  Kohler/Kreuter
// Creator kkstata@web.de

// Intro
// -----

version 19.5
capture which soepuse
if _rc ssc install soepuse
clear

local gsoep ~/boxup/LMES/Data/SOEP/soep38/soepdata/raw


// Retrieval
// ---------

soepuse ///
  d1110484 d1110485 d1110486 d1110487 d1110488 d1110489 d1110490  ///
  d1110491 d1110492 d1110493 d1110494 d1110495 d1110496 d1110497  ///
  d1110498 d1110499 d1110400 d1110401 d1110402 d1110403 d1110404  ///
  d1110405 d1110406 d1110407 d1110408 d1110409 d1110410 d1110411  ///
  d1110412 d1110413 d1110414 d1110415 d1110416 d1110417 d1110418  ///
  d1110419 d1110420  ///
  e1110184 e1110185 e1110186 e1110187 e1110188 e1110189 e1110190  ///
  e1110191 e1110192 e1110193 e1110194 e1110195 e1110196 e1110197  ///
  e1110198 e1110199 e1110100 e1110101 e1110102 e1110103 e1110104  ///
  e1110105 e1110106 e1110107 e1110108 e1110109 e1110110 e1110111  ///
  e1110112 e1110113 e1110114 e1110115 e1110116 e1110117 e1110118  ///
  e1110119 e1110120 ///
  i1110284 i1110285 i1110286 i1110287 i1110288 i1110289 i1110290  ///
  i1110291 i1110292 i1110293 i1110294 i1110295 i1110296 i1110297  ///
  i1110298 i1110299 i1110200 i1110201 i1110202 i1110203 i1110204  ///
  i1110205 i1110206 i1110207 i1110208 i1110209 i1110210 i1110211  ///
  i1110212 i1110213 i1110214 i1110215 i1110216 i1110217 i1110218  ///
  i1110219 i1110220 ///
  p1110184 p1110185 p1110186 p1110187 p1110188 p1110189 p1110190  ///
  p1110191 p1110192 p1110193 p1110194 p1110195 p1110196 p1110197  ///
  p1110198 p1110199 p1110100 p1110101 p1110102 p1110103 p1110104  ///
  p1110105 p1110106 p1110107 p1110108 p1110109 p1110110 p1110111  ///
  p1110112 p1110113 p1110114 p1110115 p1110116 p1110117 p1110118  ///
  p1110119 p1110120 ///	
  using `gsoep' ///
  , ftyp(pequiv) waves(1984/2020) design(10) keep(sex gebjahr)

merge m:1 cid using `gsoep'/../design ///
  , keepusing(rgroup hsample design strat psu intid) keep(3) nogen

// Subsample of dataset
// --------------------

local full = _N
keep if inrange(rgroup,1,4)   // 4 Random Groups, no overlap with data1
keep if inrange(hsample,1,6) | inlist(hsample,10,11) // We use standard samples only

drop ?netto ??netto rgroup // We drop current household number downstream

local reduced = _N/`full'
di `reduced'

// Set varnames, value labels and variable labels
// ----------------------------------------------

label variable pid "Never changing person ID"
label variable cid "Original household number"

label variable sex "Gender"
lab def sex 1 "Male" 2 "Female", modify

ren gebjahr ybirth
label variable ybirth "Year of birth" 

ren p11101?? lsat#, renumber(1984)
foreach var of varlist lsat* {
	lab val `var' scale11
}
label define scale11 ///
  0 "Completely dissatisfied"  ///
  5 "Intermediate" ///
  10 "Completely satisfied"

ren i11102?? hhinc#,  renumber(1984)
ren e11101?? whours#, renumber(1984)

ren d11104?? mar#, renumber(1984)
foreach var of varlist mar* {
	lab val `var' mar
}
label define mar ///
  1 "Married"  ///
  2 "Single" ///
  3 "Widowed" ///
  4 "Divorced" ///
  5 "Separated"


ren hsample sample
label variable sample "Subsample identifier"
label define sample  ///
  1 "A (West Germany)" ///
  2 "B (Foreigner)" ///
  3 "C (East Germany)" ///
  4 "D (Immigrant)" ///
  5 "E (Refreshment)" ///
  6 "F (Innovation)"  ///
  7 "G (High income)" ///
  8 "H (Refreshment)" ///
  9 "I (Incentivization)" 
label value sample sample

label variable psu "Primary sampling units"

label variable intid "Interviewer number"

ren design dweight
label variable dweight "Design weights"

ren strat strata
label variable strata "Strata"

// Anonymizing
// -----------

set seed 741967

// Merge PSUs with less than 10 observations
generate double r = runiform()

bysort psu (r): generate N = _N
count if N <= 10
xtile newpsu = psu if N<=10, nquantiles(`=int(r(N)/10)')
bysort newpsu (r): replace psu = psu[1] if N<=10
drop N newpsu

// Create fictitious Identifiers for cid and pid
bysort cid (r): generate tag = 1 - (_n==1)
sort tag r
generate long cid_n = int(_n * 50) + int(rnormal(0,10)) if !tag
bysort cid_n (r): assert _N==1 if !tag
by cid (cid_n r), sort: replace cid_n = cid_n[1]

summarize cid_n, meanonly
local maxcid_n = r(max)

bysort cid_n (r): generate long pid_n = (cid_n*100)+_n

replace pid=pid_n
replace cid=cid_n
drop cid_n pid_n tag r 

// Create fictitious Interviewer number
// Create fictitious interviewer number
levelsof intid if intid>0, local(K)
replace intid = 10 if intid== `:word 1 of `K''
replace intid = 23 if intid== `:word 2 of `K''
replace intid = 38 if intid== `:word 3 of `K''
generate intid_n = 40 + _n*10 + int(rnormal()) 
bysort intid (pid): replace intid = intid_n[1] if intid > 38
drop intid_n

// Add random noise to Household income
ren hid_* hid#, renumber(1984)
sort pid
forv year=1984(1)2009 {
	replace hhinc`year' =  ///
	  cond(hhinc`year' <= 100,  ///
	  round(hhinc`year' + rnormal(0,hhinc`year'/10)) , ///
	  round(hhinc`year' + rnormal(0,100))) ///
	  if hhinc`year' > 0 & hhinc`year' < .

	_pctile hhinc`year' if hhinc`year'>0, percentiles(99)
	local y = r(r1)
	_pctile hhinc`year' if hhinc`year'>= `y', percentiles(50)
	replace hhinc`year' = round(r(r1) + rnormal(0,100)) if hhinc`year' >=`y'
	note hhinc`year': Top 1% is random value around Median of top 1 percent
	replace hhinc`year' = . if hhinc`year'<0
	by hid`year' (pid), sort: replace hhinc`year' = hhinc`year'[1]
}
drop hid*


// Missing Values
// --------------
mvdecode _all, mv(-3=.c \ -2 = .b \ -1 = .a)

foreach var of varlist _all {
	local label: value label `var'
	if "`label'" != "" {
		label define `label'  ///
		  .a "Refusal"  ///
		  .b "Does not apply"  ///
		  .c "Inconsistent" , modify
	}
}
 

// End matters
// -----------

// Rescale weights
replace dweight = dweight * 1/`reduced'

order ///
  pid cid sex ybirth mar* hhinc* whours* lsat*  ///
  sample intid cid strata psu dweight 

label data "SOEP 1984-2020 (Kohler/Kreuter/Haensch)"

drop if dweight==0 

compress
sort cid pid

foreach var of varlist mar* {
	label variable `var' "Marital status of individual"
}

foreach var of varlist hhinc* {
	label variable `var' "HH post-government income"
}

foreach var of varlist whours* {
	label variable `var' "Annual work hours of individual"
}

save data2w, replace

// Create data2agg
keep pid lsat* hhinc* dweight

reshape long lsat hhinc, i(pid) j(wave)
collapse lsat hhinc [aw=dweight], by(wave)
format %2.1f lsat

label data "Mean life satisfaction 1984-2020 (Kohler/Kreuter/Haensch)"
label variable wave "Year"
label variable  lsat "Mean life satisfaction"
label variable hhinc "Mean household income"

save data2agg, replace

exit
	
	
