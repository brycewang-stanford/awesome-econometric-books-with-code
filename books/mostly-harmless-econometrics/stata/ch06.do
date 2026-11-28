* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 6 --
* Stata reference run. Figure 6.1.1 (simulated data, drawn once by
* mhe_data.py), Figure 6.1.2 (Lee 2008), Figure 6.2.1 and Table 6.2.1
* (Angrist and Lavy 1999: AngristLavy_Table2.do and AngristLavy_Table4.do
* with the authors' mmoulton_post.do). Run `python mhe_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
parity_open ch06
quietly do "$mhe/mmoulton_post.do"

* Figure 6.1.1  The sharp RD design: linear, nonlinear, and nonlinearity
*               mistaken for a discontinuity (lfit/qfit on each side of 0.5)
import delimited using "$mhe/fig6_1_1.csv", clear asdouble
gen double x2 = x^2
gen byte d = x > 0.5
foreach side in "x < 0.5" "x > 0.5" {
    local s = cond("`side'" == "x < 0.5", "l", "r")
    reg y_linear x if `side'
    pex ex6_1_1_lin_`s'
    reg y_nonlin x x2 if `side'
    pex ex6_1_1_non_`s'
    reg y_mistake x if `side'
    pex ex6_1_1_mis_`s'
}

* Figure 6.1.2  Lee (2008): the probability of winning election t+1 and past
*               victories, by the Democratic margin of victory in election t
use "$mhe/individ_final", clear
egen i005 = cut(difshare), at(-1(0.005)1.005)
forvalues p = 1/4 {
    gen double poly_`p' = difshare^`p'
}
gen byte d = difshare >= 0
forvalues p = 1/4 {
    gen double d_poly_`p' = d * poly_`p'
}
logit myoutcomenext poly_1 poly_2 poly_3 poly_4 d d_poly_1 d_poly_2 d_poly_3 d_poly_4
pex ex6_1_2_logit
predict double next_pr, pr
collapse (mean) m_next = myoutcomenext mp_next = next_pr m_vic = mofficeexp ///
    mp_vic = mpofficeexp (count) n = myoutcomenext, by(i005)
count if !missing(i005)
psc ex6_1_2_nbins r(N)
keep if i005 > -0.251 & i005 < 0.251
gen k = round(i005 * 200)
forvalues i = 1/`=_N' {
    local k = k[`i']
    local tag = cond(`k' < 0, "m" + string(-`k'), "p" + string(`k'))
    psc ex6_1_2_next_`tag' m_next[`i']
    psc ex6_1_2_fit_`tag' mp_next[`i']
    psc ex6_1_2_vic_`tag' m_vic[`i']
}

* Figure 6.2.1  The fraction of ... Maimonides' rule: average class size by
*               enrollment, fifth and fourth grades
foreach g in 5 4 {
    use "$mhe/final`g'", clear
    keep if 1 < classize & classize < 45 & c_size > 5
    collapse classize, by(c_size)
    psc ex6_2_1_g`g'_ncells _N
    forvalues i = 1/`=_N' {
        psc ex6_2_1_g`g'_cs`=c_size[`i']' classize[`i']
    }
}

* Table 6.2.1  OLS and fuzzy RD estimates of the effect of class size on
*              fifth-grade test scores: conventional and Moulton-corrected
*              standard errors (clustered by school)
use "$mhe/final5", clear
replace avgverb= avgverb-100 if avgverb>100
replace avgmath= avgmath-100 if avgmath>100
g func1= c_size/(int((c_size-1)/40)+1)
replace avgverb=. if verbsize==0
replace passverb=. if verbsize==0
replace avgmath=. if mathsize==0
replace passmath=. if mathsize==0
keep if 1<classize & classize<45 & c_size>5
keep if c_leom==1 & c_pik<3

* OLS (AngristLavy_Table2.do)
foreach y in avgmath avgverb {
    sum `y'
    psc ex6_2_1_mean_`y' r(mean)
    local c = 0
    foreach x in "classize" "classize tipuach" "classize tipuach c_size" {
        local ++c
        reg `y' `x'
        pex ex6_2_1_`y'_ols`c'
        mmoulton `y' `x', cluvar(schlcode)
        pex ex6_2_1_`y'_ols`c'_m
    }
}

* 2SLS with Maimonides' rule as the instrument (AngristLavy_Table4.do)
keep if avgverb~=.
g byte disc= (c_size>=36 & c_size<=45) | (c_size>=76 & c_size<=85) | ///
    (c_size>=116 & c_size<=125)
g c_size2= (c_size^2)/100
g trend= c_size if c_size>=0 & c_size<=40
replace trend= 20+(c_size/2) if c_size>=41 & c_size<=80
replace trend= (100/3)+(c_size/3) if c_size>=81 & c_size<=120
replace trend= (130/3)+(c_size/4) if c_size>=121 & c_size<=160
foreach y in avgmath avgverb {
    local c = 0
    foreach x in "tipuach" "tipuach c_size" "tipuach c_size c_size2" "trend" {
        local ++c
        ivreg `y' (classize=func1) `x'
        pex ex6_2_1_`y'_iv`c'
        mmoulton `y' (classize=func1) `x', clu(schlcode) 2sls
        pex ex6_2_1_`y'_iv`c'_m
    }
    foreach x in "tipuach" "tipuach c_size" {
        local ++c
        ivreg `y' (classize=func1) `x' if disc==1
        pex ex6_2_1_`y'_iv`c'
        mmoulton `y' (classize=func1) `x' if disc==1, clu(schlcode) 2sls
        pex ex6_2_1_`y'_iv`c'_m
    }
}

parity_close
