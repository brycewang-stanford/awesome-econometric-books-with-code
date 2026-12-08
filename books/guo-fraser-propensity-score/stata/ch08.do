* Guo and Fraser, Propensity Score Analysis, Chapter 8 (Section 8.4).
* Needs Abadie et al.'s nnmatch (Stata Journal st0072):
*   net install st0072_1, from(http://www.stata-journal.com/software/sj4-3)
* Section 8.4.2 uses teffects nnmatch (= nnmatch with -population-).
clear all
do gf_setup.do
parity_open ch08

* 8.4.1
use "$psa/ch8/cds_pcss97", clear
local x male black age97 pcged97 mratio96 pcg_adc
regress pcss97 kuse `x'
pex sec8_4_1_ols
foreach v in kuse `x' {
    quietly regress pcss97 kuse `x'
    quietly estat hettest `v'
    pnum sec8_4_1_hettest chi2_`v' r(chi2)
}
foreach tc in ate att atc {
    local T = upper("`tc'")
    nnmatch pcss97 kuse `x', m(4) tc(`tc') population bias(bias) robust(4)
    file write pfile "sec8_4_1_p`tc',P`=substr("`T'",2,2)'," %21.0g (el(e(b),1,1)) "," %21.0g (e(se)) _n
    file write pfile "sec8_4_1_p`tc',_N," %21.0g (e(N)) "," _n
    nnmatch pcss97 kuse `x', m(4) tc(`tc') bias(bias) robust(4)
    psc sec8_4_1_s`tc' el(e(b),1,1)
}

* 8.4.2: 7 outcomes x 2 grades x 3 comparisons x 50 imputations
local base ageyc fmale blck whit hisp pcedu ipovl pcemft fthr tchange
local y_aca icsacach
local x_aca dicsagg2 dicsint2 dccereg2 dccscom2 dccpros2 draggr2
local y_agg icsaggch
local x_agg dicsaca2 dicsint2 dccpros2
local y_emrg cceregch
local x_emrg dicsaca2 dicsint2
local y_int icsintch
local x_int dicsagg2 dicsaca2 dccereg2 dccscom2 dccpros2 draggr2
local y_pros ccprosch
local x_pros dicsagg2 dicsaca2 dicsint2
local y_ragg raggrch
local x_ragg dicsaca2 dicsint2
local y_scom ccscomch
local x_scom dicsaca2 dicsint2
tempname post
tempfile res
postfile `post' str16 key m double(b se n) using `res'
foreach g in g4 g5 {
    foreach fam in aca agg emrg int pros ragg scom {
        forvalues i = 1/50 {
            foreach comp in tot adq hi {
                use "$psa/ch8/`g'`fam'`i'", clear
                if "`comp'" == "tot" gen treat = intbl
                if "`comp'" == "adq" {
                    gen treat = mcmin >= 240 & mcmin < 380
                    replace treat = . if mcmin >= 380
                }
                if "`comp'" == "hi" {
                    gen treat = mcmin >= 380
                    replace treat = . if mcmin > 0 & mcmin < 380
                }
                quietly teffects nnmatch (`y_`fam'' `base' `x_`fam'') (treat), atet nneighbor(4) ///
                    biasadj(`base' `x_`fam'') vce(robust, nn(4)) metric(ivariance)
                post `post' ("`comp'_`g'`fam'") (`i') (_b[ATET:r1vs0.treat]) (_se[ATET:r1vs0.treat]) (e(N))
            }
        }
    }
}
postclose `post'
use `res', clear
* the authors' pooling (post_match_agg345): Rubin's rules over the 50 files
bysort key: egen double Q = mean(b)
gen double v = se^2
bysort key: egen double U = mean(v)
gen double dev2 = (b - Q)^2
bysort key: egen double B = total(dev2)
replace B = B / 49
gen double T = U + (1 + 1/50) * B
bysort key: egen double obs = mean(n)
bysort key: keep if _n == 1
forvalues j = 1/`=_N' {
    local k = key[`j']
    local q = Q[`j']
    local s = sqrt(T[`j'])
    local o = obs[`j']
    file write pfile "sec8_4_2_mi_nn,`k'," %21.0g (`q') "," %21.0g (`s') _n
    file write pfile "sec8_4_2_n,n_`k'," %21.0g (`o') ",0" _n
}
parity_close
