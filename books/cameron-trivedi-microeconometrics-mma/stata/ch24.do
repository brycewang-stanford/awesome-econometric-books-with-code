* Cameron and Trivedi, Chapter 24 -- clustered data (mma24p1olscluster.do,
* mma24p2poiscluster.do): Vietnam VLSS, households within communes. The
* cluster bootstraps use the shared draws of mma_sim.py (a commune drawn
* twice becomes two clusters).
clear all
do mma_setup.do
parity_open ch24

capture program drop bootrows
program define bootrows
    * expand the r-th resample, each copy of a commune a new commune
    args r
    keep if w`r' > 0
    expand w`r'
    bysort __row: gen int k = _n
    replace COMMUNE = COMMUNE*1000 + k
    drop k
end

* ---- Table 24.2 ----
use "$mma/vietnam_ex1.dta", clear
rename (sex age comped98 farm hhsize commune lhhexp1 lhhex12m) /*
    */ (SEX AGE EDUC FARM HHSIZE COMMUNE LNHHEXP LNEXP12M)
global XL LNHHEXP AGE SEX HHSIZE FARM EDUC
keep if !missing(LNEXP12M, LNHHEXP, AGE, SEX, HHSIZE, FARM, EDUC)
regress LNEXP12M $XL
pex sec24_7_ols
regress LNEXP12M $XL, robust
pex sec24_7_ols_het
regress LNEXP12M $XL, cluster(COMMUNE)
pex sec24_7_ols_clust
xtset COMMUNE
xtreg LNEXP12M $XL, re
pex sec24_7_re
estimates store re
xttest0
psc sec24_7_xttest0 r(lm)
xtreg LNEXP12M $XL, fe
pex sec24_7_fe
estimates store fe
hausman fe re
psc sec24_7_hausman r(chi2)
xtreg LNEXP12M $XL, mle
pex sec24_7_remle
xtreg LNEXP12M $XL, pa
pex sec24_7_pa

gen long __row = _n
pbootw ch24_ols
tempname pp
tempfile fp
local vars
foreach e in ols fe re {
    foreach v in $XL _cons {
        local vars `vars' `e'_`v'
    }
}
postfile `pp' double(`vars') using `fp'
forvalues r = 1/500 {
    preserve
    quietly {
        bootrows `r'
        xtset COMMUNE
        local p
        regress LNEXP12M $XL
        foreach v in $XL _cons {
            local p `p' (`: di %21.0g _b[`v']')
        }
        xtreg LNEXP12M $XL, fe
        foreach v in $XL _cons {
            local p `p' (`: di %21.0g _b[`v']')
        }
        xtreg LNEXP12M $XL, re
        foreach v in $XL _cons {
            local p `p' (`: di %21.0g _b[`v']')
        }
        post `pp' `p'
    }
    restore
}
postclose `pp'
preserve
use `fp', clear
foreach e in ols fe re {
    local out
    foreach v in $XL _cons {
        quietly summarize `e'_`v'
        local out `out' `v' `: di %21.0g r(sd)'
    }
    pnum sec24_7_bootse_`e' `out'
}
restore

* ---- Table 24.3 ----
use "$mma/vietnam_ex2.dta", clear
rename (COMPED98 ILLDUM INJDUM HLTHINS lnhhinc commune) (EDUC ILLNESS INJURY INSURANCE LNHHEXP COMMUNE)
global XP LNHHEXP INSURANCE SEX AGE MARRIED ILLDAYS ACTDAYS INJURY ILLNESS EDUC
keep if !missing(PHARVIS, LNHHEXP, INSURANCE, SEX, AGE, MARRIED, ILLDAYS, ACTDAYS, INJURY, ILLNESS, EDUC)
poisson PHARVIS $XP
pex sec24_7_pois
poisson PHARVIS $XP, robust
pex sec24_7_pois_het
poisson PHARVIS $XP, cluster(COMMUNE)
pex sec24_7_pois_clust
xtset COMMUNE
xtpoisson PHARVIS $XP, re
pex sec24_7_pois_re
pnum sec24_7_pois_re_aux ln_alpha _b[/lnalpha] se_ln_alpha _se[/lnalpha] ll e(ll)
xtpoisson PHARVIS $XP, fe
pex sec24_7_pois_fe

gen long __row = _n
pbootw ch24_pois
tempname pq
tempfile fq
local vars
foreach v in $XP _cons {
    local vars `vars' pois_`v'
}
foreach v in $XP {
    local vars `vars' pois_fe_`v'
}
foreach v in $XP _cons {
    local vars `vars' pois_re_`v'
}
postfile `pq' double(`vars') using `fq'
forvalues r = 1/50 {
    preserve
    quietly {
        bootrows `r'
        xtset COMMUNE
        local p
        poisson PHARVIS $XP
        foreach v in $XP _cons {
            local p `p' (`: di %21.0g _b[`v']')
        }
        xtpoisson PHARVIS $XP, fe
        foreach v in $XP {
            local p `p' (`: di %21.0g _b[`v']')
        }
        xtpoisson PHARVIS $XP, re
        foreach v in $XP _cons {
            local p `p' (`: di %21.0g _b[`v']')
        }
        post `pq' `p'
    }
    restore
}
postclose `pq'
use `fq', clear
foreach e in pois pois_fe pois_re {
    local out
    local vl = cond("`e'" == "pois_fe", "$XP", "$XP _cons")
    foreach v of local vl {
        quietly summarize `e'_`v'
        local out `out' `v' `: di %21.0g r(sd)'
    }
    pnum sec24_7_bootse_`e' `out'
}

parity_close
