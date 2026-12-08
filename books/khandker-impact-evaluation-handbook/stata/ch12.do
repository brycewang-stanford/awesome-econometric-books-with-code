* Khandker, Koolwal and Samad, Handbook on Impact Evaluation, Chapter 12:
* randomized impact evaluation (original/random.do), in Stata 18 syntax.
clear all
do hie_setup.do
parity_open ch12

hie_use hh_98
egen progvillm = max(dmmfd), by(vill)
egen progvillf = max(dfmfd), by(vill)

foreach s in m f {
    local part = cond("`s'" == "m", "dmmfd", "dfmfd")
    local prog progvill`s'

    * programme placement
    ttest lexptot, by(`prog')
    pttest ex12_1_`s'
    regress lexptot `prog'
    pex ex12_2_`s'
    regress lexptot `prog' $X [pw=weight]
    pex ex12_3_`s'

    * programme participation
    ttest lexptot, by(`part')
    pttest ex12_4_`s'
    regress lexptot `part'
    pex ex12_5_`s'
    regress lexptot `part' $X [pw=weight]
    pex ex12_6_`s'
    regress lexptot `part' `prog' $X [pw=weight]
    pex ex12_7_`s'

    * participation within programme villages
    regress lexptot `part' if `prog'==1 [pw=weight]
    pex ex12_8_`s'
    regress lexptot `part' $X if `prog'==1 [pw=weight]
    pex ex12_9_`s'

    * spillovers: placement among non-participants
    regress lexptot `prog' if `part'==0 [pw=weight]
    pex ex12_10_`s'
    regress lexptot `prog' $X if `part'==0 [pw=weight]
    pex ex12_11_`s'
}

parity_close
