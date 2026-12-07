// Creates main example file for Data analysis using Stata
// -------------------------------------------------------
// ukohler@uni-potsdam.de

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
  bkp_01_07 ///
  bkp_168_01 bkp_168_02 bkp_168_03 bkp_168_04 bkp_168_05 bkp_168_06  ///
  bkp_168_07 bkp_168_08 bkp_168_09 bkp_168_10 bkp_168_11 bkp_168_12  ///
  bkp_169 bkp_170 bkp_171_01 bkp_172  ///
  using `gsoep' ///
  , ftyp(p) waves(2020) keep(sex gebjahr hid_2017) design(any)

soepadd cnstyrmax20 seval20 size20 room20 ///
  eqpfhea20 eqpter20 eqpbas20  ///
  eqpgar20 eqpalm20 eqpsol20 eqpair20  ///
  eqplif20 eqpnrj20               ///
  rent20 moveyr20 typ1hh20 owner20 ///
  , ftyp(hgen) waves(2020)

soepadd ///
d1110420 d1110520 d1110620 d1110920 ///
  i1110220 i1111020  ///
  l1110120  ///
  h1110120  ///
  m1112520 m1112620 m1112720  /// ///
  w1110120 ///
  p1110120, ftyp(pequiv) waves(2020) 

soepadd  ///
  egp08_20 emplst20 bkpsbil bkpbbil01 bkpbbil02 bkpbbil03 ///
     , ftyp(pgen) waves(2020)


// We merge data from other years for some variables
rename hid_2017 hid
merge m:1 cid hid using `gsoep'/bhhbrutto, keepusing(bhwum1 bhwum3) nogen
drop hid

merge m:1 cid using `gsoep'/../design ///
  , keepusing(rgroup hsample design strat psu intid) keep(3) nogen

keep if inrange(bknetto,10,19)

// Teaching dataset
// -----------------

local full = _N

// Teaching dataset
keep if inrange(rgroup,5,8)       
drop rgroup
// We use standard samples only
keep if inrange(hsample,1,6) | inlist(hsample,10,11) 
local reduced = _N/`full'
di `reduced'

//  Program to rename variables and store original name
//  ---------------------------------------------------

capture program drop umben
program umben
	ren `1' `2'
	note `2': Official SOEP name: `1'
	if "`3'" != "" label variable `2' "`3'"
end


capture program drop cleanlabel
program cleanlabel
	local lname: value label `1'
	levelsof `1', local(K)
	foreach k of local K {
		local oldlab: label (`1') `k'
		local newlab: subinstr local oldlab "`k'" "", all
		local newlab: subinstr local newlab "[]" "", all
		local newlab = trim("`newlab'")
		label define `1' `k' "`newlab'", modify
	}
	label value `1' `1'
end

// Define frequently used variable labels
// --------------------------------------

label define scale11 ///
  0 "Completely dissatisfied"  ///
  5 "Intermediate" ///
  10 "Completely satisfied"

label define scale2 ///
  1 "Yes" ///
  2 "No"

label define much4 ///
  1 "Very much" ///
  2 "Much" ///
  3 "Not much" ///
  4 "Not at all"

label define strong5 ///
  1 "Very strong" ///
  2 "Strong" ///
  3 "Moderate" ///
  4 "Fairly weak" ///
  5 "Very weak"

label define concern3 ///
  1 "Very concerned" ///
  2 "Somewhat concerned" ///
  3 "Not concerned at all"


// Set varnames, value labels, and variable labels
// ----------------------------------------------

label variable pid "Never changing person ID"
label variable cid "Original household number"

label variable sex "Gender"
lab def sex 1 "Male" 2 "Female", modify

umben gebjahr ybirth "Year of birth" 

umben hid_2020 hid2020 "Current household number"

umben bkp_01_07 dsat
label variable dsat "Satisfaction with dwelling"
label value dsat scale11

umben bkp_169 polint "Political interests"
label value polint much4

umben bkp_170 pia "Supports political party"
label value pia scale2

generate pib:pib = 1 if bkp_171_01 == 1
replace pib = 2 if inlist(bkp_171_01,2,3,13)
replace pib = 3 if bkp_171_01==4
replace pib = 4 if bkp_171_01==5
replace pib = 5 if bkp_171_01==6
replace pib = 6 if bkp_171_01==27
replace pib = 7 if bkp_171_01==8 | bkp_171_01==7
replace pib = 8 if inlist(bkp_171_01,10,11,14,15,16,17,21,22,23,30)
label variable pib "Political party supported"
label define pib ///
  1 "SPD" ///
  2 "CDU/CSU" ///
  3 "FDP" ///
  4 "Greens/B90" ///
  5 "Linke" ///
  6 "AfD"  ///
  7 "Other parties" ///
  8 "Several parties"
drop bkp_171_01


umben bkp_172 pic "Amount of support for political party"
label value pic strong5

umben bkp_168_01 wor01 "Worried about economic development"
umben bkp_168_02 wor02 "Worried about finances"
umben bkp_168_03 wor03 "Worried about stability of financial markets"
umben bkp_168_04 wor04 "Worried about own health"
umben bkp_168_05 wor05 "Worried about environment"
umben bkp_168_06 wor06 "Worried about consequences from climate change"
umben bkp_168_07 wor07 "Worried about peace"
umben bkp_168_08 wor08 "Worried about global terrorism "
umben bkp_168_09 wor09 "Worried about crime in Germany"
umben bkp_168_10 wor10 "Worried about immigration to Germany"
umben bkp_168_11 wor11 "Worried about hostility to foreigners"
umben bkp_168_12 wor12 "Worried about job security"
foreach var of varlist wor* {
	label value `var' concern3
}

umben moveyr20 ymove "Year moved into dwelling"

umben cnstyrmax20 ybuild "Year house was build"

umben seval20 seval "Adequacy of living space in housing unit"
label define seval  ///
  1 "Much too small" ///
  2 "A bit too small" ///
  3 "Just right" ///
  4 "A bit too large" ///
  5 "Much too large"
label value seval seval

umben eqpfhea20 eqphea "Dwelling has floor heating"
umben eqpter20 eqpter "Dwelling has balcony/terrace"
umben eqpbas20 eqpbas "Dwelling has basement"
umben eqpgar20 eqpgar "Dwelling has garden"
umben eqpalm20 eqpalm "Dwelling has alarm system"
umben eqpsol20 eqpsol "Dwelling has solar system"
umben eqpair20 eqpair "Dwelling has air conditioner"
umben eqplif20 eqplif "Dwelling has elevator"
umben eqpnrj20 eqpnrj "Dwelling has alternative energy source"
foreach var of varlist eqp* {
	label value `var' scale2
}

umben size20 size  "Size of housing unit in ft.^2"
replace size = round(size * 10.76391,1) if size

umben room20 rooms  "Number of rooms larger than 65 ft.^2"

umben rent20 rent  "Rent minus heating costs in USD"
replace rent = rent/0.78 if rent > 0 // Big Mac Index, 21 Juli 2010


umben owner20 renttype "Status of living"
label define renttype  ///
  1 "Owner" ///
  2 "Main tenant" ///
  3 "Subtenant" ///
  5 "Residential home"
label value renttype renttype

umben typ1hh20 hhtyp "Household typology"
label define hhtyp  ///
1 "1-Pers.-HH"  ///
  2 "Couple without children" ///
  3 "Single parent" ///
  4 "Couple with children <= 16" ///
  5 "Couple with children > 16" ///
  6 "Couple with children <= 16 and > 16" ///
  7 "Multiple generation HH" ///
  8 "Other combination"
label value hhtyp hhtyp

umben bhwum1 area1 "Residential area: Type of house"
label define area1 ///
  1 "Farm house" ///
  2 "1-2 fam. house" ///
  3 "1-2 fam. row house" ///
  4 "Apt. in 3-4 unit bldg." ///
  5 "Apt. in 5-8 unit bldg." ///
  6 "Apt. in 9+ unit bldg." ///
  7 "High rise" ///
  8 "Other building" 
label value area1 area1

umben bhwum3 area2 "Residential area: Rental housing"
label define area2 ///
  1 "Res. area old" ///
  2 "Res. area new" ///
  3 "Mixed resid., comm. area" ///
  4 "Commercial area" ///
  5 "Industrial area" ///
  6 "Other"
label value area2 area2

umben d1110420 mar "Marital status of individual" 
cleanlabel mar

umben d1110520 rel2head "Relationship to HH head"
cleanlabel rel2head

umben d1110620 hhsize "Number of persons in HH"
umben d1110920 yedu "Number of years of education"
umben i1110220 hhinc "HH post-government income"
umben i1111020 income "Individual labor earnings"
umben h1110120 hhsize0to14 "Number of HH members age 0-13"

umben l1110120 state "State of residence"
cleanlabel state

umben m1112520 hsat "Satisfaction with health"
label value hsat scale11

umben m1112620 heval "Current self-rated health status"
cleanlabel heval

umben m1112720 dvisits

umben p1110120 lsat
label value lsat scale11

umben emplst20 emp "Status of employment"
label define emp  ///
  1 "Full time" ///
  2 "Part time" ///
  3 "Retraining" ///
  4 "Irregular"  ///
  5 "Not employed"  ///
  6 "Sheltered workshop" 
label value emp emp

umben egp08_20 egp "Social class (EGP)"
label define egp  ///
1 "Service class 1" ///
2 "Service class 2" ///
3 "Higher routine non-manuals" ///
4 "Lower routine non-manuals" ///
5 "Large proprietors (> 10 employees)" ///
6 "Small proprietors (< 10 employees)" ///
8 "Skilled manual workers" ///
9 "Semi- and unskilled manual workers" ///
10 "Farm worker" ///
11 "Farmers" ///
15 "Unemployed" ///
18 "Retired"
label value egp egp

umben bkpsbil edu "Education"
label define edu ///
  1 "Elementary" ///
  2 "Intermediate"  ///
  3 `""Fachhochschulreife""' ///
  4 "Maturity qualification" ///
  5 "Other" ///
  6 "Not completed" ///
  7 "Still in school"
label value edu edu

generate voc:voc = 1 if inlist(bkpbbil01,1,6)
replace voc = 2 if inlist(bkpbbil01,2,3)
replace voc = 3 if inlist(bkpbbil01,4,5)
replace voc = 5 if inlist(bkpbbil02,1,4,5,9,8,10) 
replace voc = 6 if inlist(bkpbbil02,2,3,6,7)
replace voc = 0 if inlist(bkpbbil03,1)
replace voc = 7 if inlist(bkpbbil03,2,3)
replace voc = -1 if bkpbbil01 == -1 &  bkpbbil02==-2 & mi(voc)
replace voc = -2 if bkpbbil01 == -2 &  bkpbbil02==-2 & mi(voc)
replace voc = -1 if bkpbbil01 == -2 &  bkpbbil02==-1 & mi(voc)
label variable voc "Vocational training/university"
label value voc voc
label define voc  ///
  0 "No occupational degree" ///
  1 "Vocational training" ///
  2 "Vocational training at college" ///
  3 "Specified college/civil servant training"  ///
  4 "Other vocational training" ///
  5 "Professional college" ///
  6 "University degree"  ///
  7 "In trainee/study"
drop bkpbbil*

ren design dweight
label variable dweight "Design weights"

ren strat strata
label variable strata "Strata"

ren hsample sample
label variable sample "Subsample identifier"
label define sample  ///
  1 "A (West Germany)" ///
  2 "B (foreigner)" ///
  3 "C (East Germany)" ///
  4 "D (immigrant)" ///
  5 "E (refreshment 1998)" ///
  6 "F (refreshment 2000)"  ///
  10 "J (refreshment 2011)" ///
  11 "K (refreshment 2012)" 
label value sample sample

label variable psu "Primary sampling units"

label variable intid "Interviewer number"
label value intid intid

umben w1110120 xweights "Cross-sectional weights"

label dir
foreach name in `r(names)' {
	forv i=-7(1)-1 {
	     label define `name' `i' "", modify
	}
}
label define sex 3 "", modify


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

// Create fictitious identifiers for cid, hid2020, and pid
bysort cid (r): generate tag = 1 - (_n==1)
sort tag r
generate long cid_n = int(_n * 50) + int(rnormal(0,10)) if !tag
bysort cid_n (r): assert _N==1 if !tag
by cid (cid_n r), sort: replace cid_n = cid_n[1]

summarize cid_n, meanonly
local maxcid_n = r(max)

generate long hid2020_n = cid_n if hid2020==cid
bysort hid2020 (r): replace tag = (1 - (_n==1)) | (hid2020==cid)
sort tag r
replace hid2020_n = `maxcid_n'  ///
  + int(_n * 50) + int(rnormal(0,10)) if !tag
bysort tag hid2020_n (r): assert _N==1 if !tag
by hid2020 (hid2020_n r), sort: replace hid2020_n = hid2020_n[1]

bysort cid_n (r): generate long pid_n = (cid_n*100)+_n

replace pid=pid_n
replace cid=cid_n
replace hid2020=hid2020_n

drop cid_n hid2020_n pid_n tag r 

// Create fictitious interviewer number
levelsof intid if intid>0, local(K)
replace intid = 10 if intid== `:word 1 of `K''
replace intid = 23 if intid== `:word 2 of `K''
replace intid = 38 if intid== `:word 3 of `K''
generate intid_n = 40 + _n*10 + int(rnormal()) 
bysort intid (pid): replace intid = intid_n[1] if intid > 38
drop intid_n

// Add random noise to income and household income
sort pid
foreach var of varlist income hhinc {
	summarize `var', meanonly
	local max = r(max)
	replace `var' =  ///
	  cond(`var' <= 100,  ///
	  round(`var' + rnormal(0,`var'/10)) , ///
	  round(`var' + rnormal(0,100))) ///
	  if `var' > 0 & `var' < .
	_pctile `var' if `var'>0, percentiles(99)
	replace `var' = round(r(r1) + rbeta(.5,2) * (`max'-r(r1))) 	/// 
	  if `var' > r(r1) & !missing(`var')
	note `var': Top 1% is random value around median of top 1% 
}
replace income = . if income < 0
replace hhinc  = . if hhinc <= 0

by hid2020 (pid), sort: replace hhinc = hhinc[1]

// Add random noise +/- 1 year to year of birth
replace ybirth = ybirth + int(runiform()*3) -2 if  /// 
  ybirth < 1992 & runiform()>.5

// Add random noise to monthly rent 
replace rent = round(rent+rnormal(0,10),1) if rent>0 

// Add random noise to Flatsize
replace size = round(size+rnormal(0,3),1) if size > 0

// Concatenate state
replace state = 0 if state == 11
replace state = 2 if state == 4
replace state = 7 if state == 10
lab def state 0 "Berlin" 2 "Hamburg/Bremen"  7 "Rhineland Palatinate/Saarland" 4 "" 10 "" 11 "" , modify

// Concatenate household size
replace hhsize = 4 if hhsize >= 4

// Concatenate persons below 14 in household
replace hhsize0to14 = 2 if hhsize0to14 >= 3

// Concatenate education
replace edu = 5 if inlist(edu,6,7)
lab def edu 6 "" 7 "", modify

// Concatenate years of education
summarize yedu if inlist(yedu,7,8,9), meanonly
local x1 = round(r(mean),.1)
summarize yedu if inlist(yedu,16,17), meanonly
local x2 = round(r(mean),.1)
replace yedu = int(yedu)
replace yedu = `x1' if inlist(yedu,7,8,9) 
replace yedu = `x2' if inlist(yedu,16,17)

// Concatenate employment status
replace emp = . if inlist(emp,3,6,-5,.a,.b,.c)
lab def emp 3 "" 6 "Other", modify

// Concatenate EGP classes
replace egp = 5 if inlist(egp,5,6,11)
replace egp = 9 if egp == 10
replace egp = -2 if egp == 7
lab def egp 5 "Self-Employed" 6 "" 10 "" 11 "", modify

// Concatenate household type
replace hhtyp = 6 if inlist(hhtyp,6,7,8)
lab def hhtyp 6 "Other" 7 "" 8 "", modify

// Concatenate ybuild
replace ybuild = round(ybuild,10) if ybuild>0
replace ybuild = 2015 if inlist(ybuild,2010,2020)

// Concatenate voc
replace voc = -3 if voc == 4

// Move some observations into other categories
generate movesome = inlist(hhsize0to14,1,2) & state==12 
sort movesome hhsize0to14 xweight
replace hhsize0to14 = 3 in -2/-1

replace movesome = edu==4 & state==15
sort movesome xweight
replace edu = 3 in l 

replace movesome = yedu==13 & state==12
sort movesome xweight
replace yedu = 14 in l

replace movesome = voc==1 & state==15
sort movesome xweight
replace voc = 4 in l

replace movesome = hhtyp==5 & state==15
sort movesome xweight
replace hhtyp = 6 in l

// Missing values
// --------------
mvdecode _all, mv(-5 = .d \  -3=.c \ -2 = .b \ -1 = .a)

foreach var of varlist _all {
	local label: value label `var'
	if "`label'" != "" {
		label define `label'  ///
		  .a "Refusal"  ///
		  .b "Does not apply"  ///
		  .c "Inconsistent"  ///
		  .d "Not asked", modify
	}
}
 

// End matters
// -----------

// Rescale weights
replace dweight = dweight * 1/`reduced'
replace xweight = xweight * 1/`reduced'

drop bknetto movesome

order ///
  pid hid2020 state ybirth sex mar edu yedu voc  ///
  emp egp income hhinc  ///
  hhsize hhsize0to14 rel2head ///
  ymove ybuild dsat size seval rooms renttype  ///
  rent eqp* hhtyp area*  ///
  dvisits heval hsat  /// 
  polint pia pib pic  ///
  lsat wor* ///
  sample intid cid strata psu dweight xweight

label data "SOEP 2020 (Kohler/Kreuter/Haensch)"

drop if dweight==0 | xweight==0

compress
sort pid

// Add some didacting features
replace income = . if inlist(pid, 8501, 8502)
replace income = . if income == 0 & runiform()< .3
drop if mi(ybirth) // just 1 obs

drop hid_1984-hid_2009

// Rescale dweight to match population size

replace dweight = dweight * 66655031/126464615
replace xweight = xweight * 66655031/126464615

save data1, replace
checksum data1.dta, save replace

// Assert class sizes
// -------------------
// (by thewes@wzb.eu)


// If this runs without notification, each group represents more than 5000 persons 

foreach byvar of varlist sex state {
	foreach checkvar of varlist edu yedu voc emp egp hhtyp hhsize  /// 
	  hhsize0to14 ybuild  {
		quietly levelsof `byvar', local(bylevels)
		foreach bylevel of local bylevels {
			quietly levelsof `checkvar', local(checklevels)
			foreach checklevel of local checklevels {
				summarize `checkvar' [aweight=xweight] 	/// 
				  if `byvar' == `bylevel'  /// 
				  & `checkvar' == `checklevel', meanonly 
				capture assert r(sum_w) >= 5000 | r(sum_w)==0
				if _rc {
					di _n				///
					  "{res}`checkvar'{txt}=={res}`=round(`checklevel',.1)'{txt}" /// 
					  " has {res}`=round(`r(sum_w)',.1)'{txt} weighted obs for "  /// 
					  "{res}`byvar'{txt}=={res}`bylevel'"
				}
				
			}
		}
	}
}

exit


