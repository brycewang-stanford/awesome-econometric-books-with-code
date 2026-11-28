* Angrist and Pischke, Mastering 'Metrics (2014), Chapter 1 -- Stata reference run.
* The book's code (table11_v2.do, table13_rev.do, table14a_rev.do,
* table14b_rev.do) plus the export lines; frmttable/putexcel output is
* replaced by pex/psc. Run `python mm_data.py` first: it puts the book's data
* in ~/.cache/mastering-metrics-data (or $MM_CACHE).
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mm" == "" {
    local cache : env MM_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mastering-metrics-data"
    global mm "`cache'"
}
parity_open ch01

* ---------------------------------------------------------------------------
* Table 1.1  Health and demographic characteristics of insured and uninsured
*            couples in the NHIS (table11_v2.do)
* ---------------------------------------------------------------------------
use "$mm/NHIS2009_clean.dta", clear
keep if marradult==1 & perweight!=0
by serial: egen hi_hsb = mean(hi_hsb1)
keep if hi_hsb!=. & hi!=.
by serial: egen numfem = total(fml)
keep if numfem==1
drop numfem
gen angrist = ( age>=26 & age<=59 & marradult==1 & adltempl>=1 )
keep if angrist==1
by serial: gen n = _N
keep if n>1

foreach g in husbands wives {
    preserve
    if "`g'" == "husbands" keep if fml == 0
    else keep if fml == 1
    foreach var in hlth nwhite age yedu famsize empl inc {
        qui sum `var' if hi==1 [aw=perweight]
        psc ex1_1_`g'_`var'_hi r(mean)
        if "`var'" == "hlth" psc ex1_1_`g'_`var'_hi_sd r(sd)
        qui sum `var' if hi==0 [aw=perweight]
        psc ex1_1_`g'_`var'_nohi r(mean)
        if "`var'" == "hlth" psc ex1_1_`g'_`var'_nohi_sd r(sd)
        reg `var' hi [aw=perweight], robust
        pex ex1_1_`g'_`var'
    }
    count if hi==1
    psc ex1_1_`g'_n_hi r(N)
    count if hi==0
    psc ex1_1_`g'_n_nohi r(N)
    restore
}

* ---------------------------------------------------------------------------
* Table 1.3  Demographic characteristics and baseline health in the RAND HIE
*            (table13_rev.do)
* ---------------------------------------------------------------------------
use "$mm/rand_initial_sample_2.dta", clear
gen any_ins=(plantype==1|plantype==2|plantype==3)
gen famid=substr(fam_identifier,3,.)
destring famid, ignore("A") replace
replace plantype_1=. if plantype==.

foreach var in female blackhisp age educper income1cpi hosp ghindx cholest systol mhi {
    qui summarize `var' if plantype == 4
    psc ex1_3_`var'_cata r(mean)
    psc ex1_3_`var'_cata_sd r(sd)
    reg `var' plantype_1 plantype_2 plantype_3, cl(famid)
    pex ex1_3_`var'
    reg `var' any_ins, cl(famid)
    pex ex1_3_`var'_any
}
forvalues p = 1/4 {
    count if plantype_`p' == 1
    psc ex1_3_n_plan`p' r(N)
}

* ---------------------------------------------------------------------------
* Table 1.4  Health expenditure and health outcomes in the RAND HIE
* Panel A: health-care use, person-years (table14a_rev.do)
* ---------------------------------------------------------------------------
use "$mm/person_years.dta", clear
merge 1:1 person year using "$mm/annual_spend.dta"
keep if _m==3
drop _m
gen plantype =.
replace plantype = 1 if plan==24
replace plantype = 2 if plan==1
replace plantype = 2 if plan==5
replace plantype = 4 if plan>=2 & plan<=4
replace plantype = 4 if plan>=6 & plan<=8
replace plantype = 3 if plan>=9 & plan<=23
gen plantype_1= (plantype==1)
gen plantype_2= (plantype==2)
gen plantype_3= (plantype==3)
gen plantype_4= (plantype==4)
gen expyear=indv_start_year+year-1
* June CPI factors (1991 dollars), as in the book's code. -gen- makes floats,
* so the inflated amounts are stored in single precision, as in the book.
gen out_inf=.
gen inpdol_inf=.
local y = 1973
foreach f in 3.07 2.76 2.53 2.39 2.24 2.09 1.88 1.65 1.5 1.41 1.37 1.31 1.27 {
    replace out_inf=outsum*`f' if expyear==`y'
    replace inpdol_inf=inpdol*`f' if expyear==`y'
    local ++y
}
gen tot_inf=inpdol_inf+out_inf
gen famid=substr(fam_identifier,3,.)
destring famid, ignore("A") replace
gen any_ins=(plantype==1|plantype==2|plantype==3)

foreach var in ftf out_inf totadm inpdol_inf tot_inf {
    qui summarize `var' if plantype == 4
    psc ex1_4a_`var'_cata r(mean)
    psc ex1_4a_`var'_cata_sd r(sd)
    reg `var' plantype_1 plantype_2 plantype_3, cl(famid)
    pex ex1_4a_`var'
    reg `var' any_ins, cl(famid)
    pex ex1_4a_`var'_any
}

* Panel B: health outcomes at exit (table14b_rev.do)
use "$mm/rand_initial_sample_2.dta", clear
gen any_ins=(plantype==1|plantype==2|plantype==3)
gen famid=substr(fam_identifier,3,.)
destring famid, ignore("A") replace
replace plantype_1=. if plantype==.

foreach var in ghindxx cholestx systolx mhix {
    qui summarize `var' if plantype == 4
    psc ex1_4b_`var'_cata r(mean)
    psc ex1_4b_`var'_cata_sd r(sd)
    reg `var' plantype_1 plantype_2 plantype_3, cl(famid)
    pex ex1_4b_`var'
    reg `var' any_ins, cl(famid)
    pex ex1_4b_`var'_any
}

parity_close
