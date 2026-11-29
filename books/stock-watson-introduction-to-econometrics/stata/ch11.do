* Stock and Watson 4e, Chapter 11 -- the Boston mortgage data (ch11.do).
clear all
do sw_setup.do
parity_open ch11

use "$sw/hmda_sw.dta", clear
gen deny = (s7 == 3)
gen pi_rat = s46/100
gen black = (s13 == 3)
summarize deny if black == 1
pnum sec11_0_black mean r(mean) N r(N)
summarize deny if black == 0
pnum sec11_0_white mean r(mean) N r(N)
regress deny pi_rat, r
pex sec11_1_lpm
regress deny pi_rat black, r
pex sec11_1_lpm_black
probit deny pi_rat, r
pex sec11_2_probit
probit deny pi_rat black, r
pex sec11_2_probit_black
logit deny pi_rat black, r
pex sec11_3_logit

gen hse_inc = s45/100
gen loan_val = s6/s50
gen ccred = s43
gen mcred = s42
gen pubrec = (s44 > 0)
gen denpmi = (s53 == 1)
gen selfemp = (s27a == 1)
gen married = (s23a == "M")
gen single = (married == 0)
gen hischl = (school >= 12)
gen probunmp = uria
gen condo = (s51 == 1)
psum sec11_4_summ pi_rat hse_inc loan_val ccred mcred pubrec denpmi selfemp single hischl probunmp condo black deny
gen ltv_med = (loan_val >= 0.80)*(loan_val <= .95)
gen ltv_high = (loan_val > 0.95)
gen blk_pi = black*pi_rat
gen blk_hse = black*hse_inc
forvalues j = 3/6 {
    gen ccred`j' = (ccred == `j')
}
gen mcred3 = (mcred == 3)
gen mcred4 = (mcred == 4)
psum sec11_5_summ deny black pi_rat hse_inc ltv_med ltv_high ccred mcred mcred3 mcred4 ccred3 ccred4 ccred5 ccred6 condo

global base black pi_rat hse_inc ltv_med ltv_high ccred mcred pubrec denpmi selfemp
global x4 $base single hischl probunmp
global x5 $x4 mcred3 mcred4 ccred3 ccred4 ccred5 ccred6 condo
global x6 $x4 blk_pi blk_hse
regress deny $base, r
pex sec11_6_col1
logit deny $base, r
pex sec11_6_col2
probit deny $base, r
pex sec11_6_col3
probit deny $x4
pex sec11_6_col4_oim
test single hischl probunmp
pnum sec11_6_col4_t_oim chi2 r(chi2) p r(p)
probit deny $x4, r
pex sec11_6_col4
test single hischl probunmp
pnum sec11_6_col4_t chi2 r(chi2) p r(p)
probit deny $x5
test single hischl probunmp
pnum sec11_6_col5_t1_oim chi2 r(chi2) p r(p)
test mcred3 mcred4 ccred3 ccred4 ccred5 ccred6
pnum sec11_6_col5_t2_oim chi2 r(chi2) p r(p)
test condo
pnum sec11_6_col5_t3_oim chi2 r(chi2) p r(p)
probit deny $x5, r
pex sec11_6_col5
test single hischl probunmp
pnum sec11_6_col5_t1 chi2 r(chi2) p r(p)
test mcred3 mcred4 ccred3 ccred4 ccred5 ccred6
pnum sec11_6_col5_t2 chi2 r(chi2) p r(p)
test condo
pnum sec11_6_col5_t3 chi2 r(chi2) p r(p)
probit deny $x6
test single hischl probunmp
pnum sec11_6_col6_t1_oim chi2 r(chi2) p r(p)
test black blk_pi blk_hse
pnum sec11_6_col6_t2_oim chi2 r(chi2) p r(p)
test blk_pi blk_hse
pnum sec11_6_col6_t3_oim chi2 r(chi2) p r(p)
probit deny $x6, r
pex sec11_6_col6
test single hischl probunmp
pnum sec11_6_col6_t1 chi2 r(chi2) p r(p)
test black blk_pi blk_hse
pnum sec11_6_col6_t2 chi2 r(chi2) p r(p)
test blk_pi blk_hse
pnum sec11_6_col6_t3 chi2 r(chi2) p r(p)

* Predicted denial probabilities at the means used by the authors
local means black 0 pi_rat .3308136 hse_inc .2553461 ltv_med .3743697 ltv_high .0323529 ///
    ccred 2.116387 mcred 1.721008 pubrec .0735294 denpmi .0201681 selfemp .1163866 ///
    single .3932773 hischl .9836134 probunmp 3.774496 mcred3 .0172269 mcred4 .0088235 ///
    ccred3 .0529412 ccred4 .0323529 ccred5 .0764706 ccred6 .0844538 condo .2882353
foreach k in 2 3 4 5 6 {
    if `k' == 2 quietly logit deny $base, r
    if `k' == 3 quietly probit deny $base, r
    if `k' == 4 quietly probit deny $x4, r
    if `k' == 5 quietly probit deny $x5, r
    if `k' == 6 quietly probit deny $x6, r
    scalar z0 = _b[_cons]
    local rest `means'
    while "`rest'" != "" {
        gettoken v rest : rest
        gettoken val rest : rest
        capture scalar z0 = z0 + _b[`v']*`val'
    }
    scalar z1 = z0 + _b[black]
    if `k' == 6 scalar z1 = z1 + _b[blk_pi]*.3308136 + _b[blk_hse]*.2553461
    if `k' == 2 pnum sec11_7_col`k' white 1/(1+exp(-z0)) black 1/(1+exp(-z1))
    else pnum sec11_7_col`k' white normal(z0) black normal(z1)
}

parity_close
