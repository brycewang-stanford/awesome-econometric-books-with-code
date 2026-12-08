* Khandker, Koolwal and Samad, Handbook on Impact Evaluation, Chapter 15:
* instrumental variables (original/iv.do), in Stata 18 syntax: ivreg becomes
* ivregress 2sls, small (ivreg's small-sample standard errors), ivendog (SSC)
* becomes estat endogenous, treatreg becomes
* etregress, `for var' becomes foreach. dmexogxt (SSC) is not run.
clear all
do hie_setup.do
parity_open ch15

capture program drop mkinstr
program define mkinstr
    * eligibility (programme village and under 50 decimals) and its interactions
    args by
    egen villmmf = max(dmmfd), by(`by')
    gen mchoice = villmmf==1 & hhland<50
    foreach v of global IVX {
        gen mch`v' = mchoice*`v'
    }
    egen villfmf = max(dfmfd), by(`by')
    gen fchoice = villfmf==1 & hhland<50
    foreach v of global IVX {
        gen fch`v' = fchoice*`v'
    }
end

*** IV by two-stage least squares
hie_use hh_98
mkinstr vill
foreach s in m f {
    local p = cond("`s'" == "m", "dmmfd", "dfmfd")
    ivregress 2sls lexptot $IVX (`p' = $IVX `s'ch*), small first
    pex ex15_1_`s'
    estat endogenous
    pnum ex15_1_`s'_endog durbin r(durbin) wu r(wu)
}
regress dfmfd $IVX fch*
pex ex15_1_f_first

*** IV by the endogenous-treatment model (the book's treatreg)
foreach s in m f {
    local p = cond("`s'" == "m", "dmmfd", "dfmfd")
    etregress lexptot $IVX, treat(`p' = $IVX `s'ch*)
    pex ex15_2_`s'
    pex ex15_2_`s'_treat, eq(`p')
    pnum ex15_2_`s'_aux rho_te e(rho) sigma_te e(sigma) lambda_te e(lambda)
}

*** IV with village fixed effects (1998/99 cross-section)
hie_use hh_98
mkinstr "vill year"
xtset vill
xtivreg lexptot year $IVX (dmmfd = $IVX mch*), fe
pex ex15_3_m
* as in iv.do: dfmfd instrumented with the male instruments
xtivreg lexptot year $IVX (dfmfd = $IVX mch*), fe
pex ex15_3_f
xtivreg lexptot year $IVX (dfmfd = $IVX fch*), fe
pex ex15_3_f_fch

*** IV with household fixed effects (1991/92-1998/99 panel)
hie_use hh_9198
mkinstr "vill year"
xtset nh
xtivreg lexptot year $IVX (dmmfd = $IVX mch*), fe
pex ex15_4_m
xtivreg lexptot year $IVX (dfmfd = $IVX fch*), fe
pex ex15_4_f

parity_close
