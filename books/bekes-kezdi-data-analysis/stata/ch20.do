* Békés and Kézdi, Chapter 20 -- designing and analyzing experiments (ch20.do).
* After the authors' ch20-wfh.do and ch20-ab-test-powercalc-pvalues.do.
clear all
do bk_setup.do
parity_open ch20

* ---- 20.1 working from home
use "$bk/wfh_tidy_person.dta", clear
order personid treatment ordertaker type quitjob phonecalls0 phonecalls1 ///
  perform10 perform11 age male second_technical high_school tertiary_technical university ///
  prior_experience tenure married children ageyoungestchild rental costofcommute ///
  bedroom internet basewage bonus grosswage
replace ageyoungestchild = . if children==0
foreach z of varlist perform10 age-grosswage ordertaker {
    quietly summarize `z' if treatment==1
    pnum ex20_1_mean_t `z' r(mean)
}
foreach z of varlist perform10 age-grosswage ordertaker {
    quietly summarize `z' if treatment==0
    pnum ex20_1_mean_c `z' r(mean)
}
foreach z of varlist perform10 age-grosswage ordertaker {
    quietly summarize `z'
    pnum ex20_1_sd `z' r(sd)
}
foreach z of varlist perform10 age-grosswage ordertaker {
    regress treatment `z', robust nohead
    * internet: one employee without it, so the robust SE of the constant is missing
    if "`z'"=="internet" pnum ex20_1_bal_internet b _b[internet] se _se[internet]
    else pex ex20_1_bal_`z'
}
pstat ex20_1_quit quitjob, stats(mean sd N) by(treatment)
pstat ex20_1_calls phonecalls1 if ordertaker==1, stats(mean sd N) by(treatment)
regress quitjob treatment , robust
pex ex20_1_reg_quit
regress phonecalls1 treatment if ordertaker==1, robust
pex ex20_1_reg_calls
regress quitjob treatment married children internet, robust
pex ex20_1_reg_quit_x
regress phonecalls1 treatment married children if ordertaker==1, robust
pex ex20_1_reg_calls_x

* ---- 20.2 A/B test: power
local proportionA = 0.01 * 0.05
power twoproportions `proportionA' `=`proportionA'*1.2'
pnum ex20_2_power planned_N r(N)
local proportionA = 0.0032 * 0.0082
power twoproportions `proportionA' `=`proportionA'*1.2'
pnum ex20_2_power actual_rates_N r(N)

* the test
clear
import excel "$bk/ab-test-summary.xlsx", sheet("Sheet1") firstrow
foreach ab in A B {
    foreach var in show clicks action {
        summarize `var' if action_type =="Action `ab'", meanonly
        local `var'_`ab' = r(mean)
    }
}
clear
local obs = `show_A' + `show_B'
set obs `obs'
generate type_b=_n>`show_A'
generate clicks = _n<=`clicks_A'
local sc= `show_B'+`clicks_B'
replace clicks = 1 if _n>`show_B'& _n<=`sc'
generate action = _n<=`action_A'
local sa=`show_B'+`action_B'
replace action = 1 if _n>`show_B' & _n<=`sa'
foreach v in clicks action {
    quietly count if `v'==1 & type_b==0
    local a = r(N)
    quietly count if `v'==1 & type_b==1
    pnum ex20_2_counts `v'_A `a' `v'_B r(N)
}
regress clicks type_b, nohead robust
pex ex20_2_clicks
regress action type_b, nohead robust
pex ex20_2_action

parity_close
