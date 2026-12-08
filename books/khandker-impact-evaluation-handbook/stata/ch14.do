* Khandker, Koolwal and Samad, Handbook on Impact Evaluation, Chapter 14:
* double difference (original/dd.do), in Stata 18 syntax.
* Needs Becker and Ichino's pscore (Stata Journal st0026_2).
clear all
do hie_setup.do
parity_open ch14

capture program drop dd_panel
program define dd_panel
    * hh_9198 with dmmfd98/dfmfd98 (participant by 1998) and their interactions with year
    hie_use hh_9198
    foreach p in dmmfd dfmfd {
        gen `p'1 = `p'==1 & year==1
        egen `p'98 = max(`p'1), by(nh)
        gen `p'yr = `p'98*year
        drop `p'1
    }
end

*** simplest implementation: the t test of the change
use "$dd/hh_9198.dta", clear
gen exptot0 = exptot if year==0
egen exptot91 = max(exptot0), by(nh)
keep if year==1
gen lexptot91 = ln(1+exptot91) if year==1
gen lexptot98 = ln(1+exptot) if year==1
gen lexptot9891 = lexptot98-lexptot91
ttest lexptot9891 if year==1, by(dmmfd)
pttest ex14_1_m
ttest lexptot9891 if year==1, by(dfmfd)
pttest ex14_1_f

*** regression implementation, household fixed effects
dd_panel
xtset nh
foreach s in m f {
    local p = cond("`s'" == "m", "dmmfd", "dfmfd")
    regress lexptot year `p'98 `p'yr
    pex ex14_2_`s'
    regress lexptot year `p'98 `p'yr $X [pw=weight]
    pex ex14_3_`s'
    xtreg lexptot year `p'98 `p'yr, fe
    pex ex14_4_`s'
    xtreg lexptot year `p'98 `p'yr $X, fe
    pex ex14_5_`s'
}

*** DD in cross-sectional data (1991)
hie_use hh_91
gen target = hhland<50
gen progvill = thanaid<25
gen progtarget = progvill*target
summarize target if progvill==1
pnum ex14_6 mean r(mean) N r(N)
regress lexptot progvill target progtarget
pex ex14_7
regress lexptot progvill target progtarget $X [pw=weight]
pex ex14_8
xtset vill
xtreg lexptot progvill target progtarget, fe
pex ex14_9
xtreg lexptot progvill target progtarget sexhead agehead educhead lnland, fe
pex ex14_10

*** first differences with the initial conditions
dd_panel
sort nh year
foreach v in lexptot dmmfd98 dfmfd98 dmmfdyr dfmfdyr $X {
    by nh: gen d`v' = `v'[2]-`v'[1]
}
foreach s in m f {
    local p = cond("`s'" == "m", "dmmfd", "dfmfd")
    regress dlexptot d`p'98 d`p'yr dsexhead dagehead deduchead dlnland dvaccess dpcirr drice ///
        dwheat dmilk doil degg $X if year==0 [pw=weight]
    pex ex14_11_`s'
}

*** DD on the common support of the propensity score
foreach s in m f {
    local p = cond("`s'" == "m", "dmmfd", "dfmfd")
    use "$dd/hh_9198.dta", clear
    gen lnland = ln(1+hhland/100)
    gen `p'1 = `p'==1 & year==1
    egen `p'98 = max(`p'1), by(nh)
    keep if year==0
    pscore `p'98 $X [pw=weight], pscore(ps98) blockid(blockf1) comsup level(0.001)
    pex ex14_12_`s'_ps
    keep if blockf1!=.
    keep nh
    merge 1:m nh using "$dd/hh_9198.dta", keep(match) nogenerate
    gen lexptot = ln(1+exptot)
    gen lnland = ln(1+hhland/100)
    gen `p'1 = `p'==1 & year==1
    egen `p'98 = max(`p'1), by(nh)
    gen `p'yr = `p'98*year
    xtset nh
    xtreg lexptot year `p'98 `p'yr $X, fe
    pex ex14_12_`s'
}

parity_close
