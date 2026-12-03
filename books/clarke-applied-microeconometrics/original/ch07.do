* ---- Code Call-out 7.1: Power curves
//Calculate standard error
local s1=(1+(350-1)*0.109)/(32*350)
local s0=(1+(350-1)*0.109)/(33*350)

local SE = sqrt(2.456^2*(`s0'+`s1'))

//Calculate power for tau=0.571
dis normal(0.571/`SE'-invnormal(0.975))

* ---- Code Call-out 7.1: Power curves
dis (invnormal(0.8)+invnormal(0.975))*`SE'

* ---- Code Call-out 7.1: Power curves
clear
set obs 51
gen effect = (_n-1)/50

gen power = normal(effect/`SE'-invnormal(0.975))

// Plot power versus effect
twoway connected power effect, ytitle("Power") ///
  xtitle("True effect ({&tau})") ylabel(, format("%03.1f")) ///
  xlabel(, format("%03.1f"))

* ---- Code Call-out 7.1: Power curves
local SDs 2.456 2.372 0.499 0.500 0.881 0.542 0.570 0.659 0.524 0.660 0.581 2.613
local ICC 0.109 0.103 0.016 0.015 0.021 0.035 0.005 0.049 0.015 0.019 0.014 0.033

tokenize `ICC'
local j=0
foreach sd of local SDs {
    local n1=(1+(350-1)*`1')/(32*350)

    local n0=(1+(350-1)*`1')/(33*350)
    local SE = sqrt(`sd'^2*(`n0'+`n1'))

    local ++j
    gen power_y`j' = normal(effect/`SE'-invnormal(0.975))
    macro shift
}

* ---- Code Call-out 7.1: Power curves
#delimit ;
twoway connected power_y1  effect if effect<0.6 
||     connected power_y2  effect if effect<0.6 
||     connected power_y3  effect if effect<0.6 
||     connected power_y4  effect if effect<0.6 
||     connected power_y5  effect if effect<0.6 
||     connected power_y6  effect if effect<0.6 
||     connected power_y7  effect if effect<0.6 
||     connected power_y8  effect if effect<0.6 
||     connected power_y9  effect if effect<0.6 
||     connected power_y10 effect if effect<0.6 
||     connected power_y11 effect if effect<0.6 
||     connected power_y12 effect if effect<0.6, 
  ytitle("Power") 
  xtitle("True effect ({&tau})") ylabel(, format("%03.1f")) 
  xlabel(, format("%03.1f")) 
  legend(order(1 "Turkish score" 2 "Math score" 
               3 "Bullying (class)" 4 "Bullying (school)"
               5 "Sensitivity" 6 "Locus of control"
               7 "Impulsivity" 8 "Perspective"
               9 "Wellbeing" 10 "Belonging"
               11 "Autonomy" 12 "Friendship"))
;
#delimit cr

* ---- Code Call-out 7.1: Power curves
local SEind = sqrt(2.456^2/22750)
gen powerNoCluster = normal(effect/`SEind'-invnormal(0.975))

// Plot power versus effect
twoway connected powerNoCluster effect, ytitle("Power") ///
  xtitle("True effect ({&tau})") ylabel(, format("%03.1f")) ///
  xlabel(, format("%03.1f"))

* ---- Code Call-out 7.1: Power curves
dis 4*(invnormal(0.8)+invnormal(0.975))^2/(0.4^2/2.456^2)
dis 4*(invnormal(0.8)+invnormal(0.975))^2/(0.3^2/2.456^2)
dis 4*(invnormal(0.8)+invnormal(0.975))^2/(0.2^2/2.456^2)
dis 4*(invnormal(0.8)+invnormal(0.975))^2/(0.1^2/2.456^2)

* ---- Code Call-out 7.1: Power curves
local SE_04 = sqrt(2.456^2/1184)
local SE_03 = sqrt(2.456^2/2104)
local SE_02 = sqrt(2.456^2/4734)
local SE_01 = sqrt(2.456^2/18938)

gen power_04 = normal(effect/`SE_04'-invnormal(0.975))
gen power_03 = normal(effect/`SE_03'-invnormal(0.975))
gen power_02 = normal(effect/`SE_02'-invnormal(0.975))
gen power_01 = normal(effect/`SE_01'-invnormal(0.975))

// Plot power versus effect
twoway connected power_04 effect if effect<0.6, ms(Oh) ///
||     connected power_03 effect if effect<0.6, ms(Sh) ///
||     connected power_02 effect if effect<0.6, ms(Dh) ///
||     connected power_01 effect if effect<0.6, ms(t) ///
  ytitle("Power") ///
  xtitle("True effect ({&tau})") ylabel(, format("%03.1f")) ///
  xlabel(0(0.1)0.6, format("%03.1f")) ///
  legend(order(1 "N=592" 2 "N=1,052" 3 "N=2,367" 4 "N=9,469"))

* ---- Code Call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
use data/Charness_Gneezy_2009, clear
replace bmi2 = . if bmi2==0
drop bmi_diff

//Keep just high treated (eight==1) and controls (eight==0)
drop if one==1

* ---- Code Call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
local vars bodyfat pulse weight bmi waist sbp dbp
foreach var in `vars' {
    gen `var'_diff = `var'1-`var'3
}

* ---- Code Call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
matrix pvalues = J(7,4,.)
matrix colnames pvalues = uncorrected Bonferroni Holm Romano-Wolf
matrix list pvalues

* ---- Code Call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
foreach var in `vars' {
    reg `var'_diff eight, robust
}

* ---- Code Call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
local vars bodyfat pulse waist bmi weight sbp dbp
matrix rownames pvalues = `vars'

* ---- Code Call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
local j = 1
foreach var in `vars' {
    qui reg `var'_diff eight, robust

    // Save p-value
    matrix results = r(table)
    local pval_`var' = results[4,1]

    //Store p-vaule in matrix
    matrix pvalues[`j',1]=`pval_`var''

    // iterate for storing
    local ++j
}
matrix list pvalues

* ---- Bonferroni’s correction
foreach num of numlist 1(1)7 {
    matrix pvalues[`num',2]=min(pvalues[`num',1]*7,1)
    local current = pvalues[`num',2]
}
matrix list pvalues

* ---- Holm’s correction
local prev = 0
foreach num of numlist 1(1)7 {
    // 8 refer to number of tests + 1, so this goes from 7, 6, ..., 1
    local m = 8-`num'

    matrix pvalues[`num',3]=min(pvalues[`num',1]*`m',1)

    //enforce monotonocity
    local current = pvalues[`num',3]
    if `current'<`prev' {
        local current = `prev'
        matrix pvalues[`num',3] = `prev'
    }

    //Save current p-value to check monotonocity next round
    local prev = `current'
}
matrix list pvalues

* ---- Romano-Wolf
local B=5000

frame create bstraps
frame bstraps: set obs `B'
frame bstraps {
    qui gen bodyfat = .
    qui gen  pulse   = .
    qui gen  waist   = . 
    qui gen  bmi     = .
    qui gen  weight  = .
    qui gen  sbp     = .
    qui gen  dbp     = .
}

* ---- Romano-Wolf
foreach var in `vars' {
    qui reg `var'_diff eight, robust
    local beta_`var' = _b[eight]
    local t_`var'    = _b[eight]/_se[eight]
}

* ---- Romano-Wolf
forvalues b=1/`B' {
    quietly {
        // Save original data, and then take a bootstrap resample
        preserve
        bsample
        foreach var in `vars' {
            reg `var'_diff eight, robust
            //Estimate t-statistic where the null of a zero effect has been imposed
            local t = abs((_b[eight]-`beta_`var'')/_se[eight])
            frame bstraps: replace `var' = `t' in `b'
        }
        // Return to original data
        restore
    }
}

* ---- Romano-Wolf
cwf bstraps
hist bodyfat, xtitle("Bootstrap null |t-statistic|")

* ---- Romano-Wolf
egen null_bodyfat = rowmax(bodyfat pulse waist bmi weight sbp dbp)
egen null_pulse   = rowmax(pulse waist bmi weight sbp dbp)
egen null_waist   = rowmax(waist bmi weight sbp dbp)
egen null_bmi     = rowmax(bmi weight sbp dbp)
egen null_weight  = rowmax(weight sbp dbp)
egen null_sbp     = rowmax(sbp dbp)
gen null_dbp      = dbp

* ---- Romano-Wolf
#delimit ;
twoway kdensity null_bodyfat
   ||  kdensity null_pulse 
   ||  kdensity null_waist
   ||  kdensity null_bmi
   ||  kdensity null_weight
   ||  kdensity null_sbp
   ||  kdensity null_dbp,
legend(order(1 "Body fat" 2 "Pulse" 3 "Waist" 4 "BMI" 
             5 "Weight" 6 "Sistolic BP" 7 "Diastolic BP") 
             pos(6) rows(2)) ylabel(, format("%02.1f"));
#delimit cr

* ---- Romano-Wolf
local prev = 0
local j = 1
foreach var in `vars' {
    count if abs(null_`var')>abs(`t_`var'')
    local p = r(N)/`B'

    //enforce monotonocity
    if `p'<`prev' local p = `prev'

    //save p-value
    matrix pvalues[`j',4] = `p'

    local prev = `p'
    local ++j
}

* ---- Romano-Wolf
matlist pvalues, border(rows) rowtitle(variables) left(2) format(%06.5f) title("Original and FWER corrected p-values")

* ---- Romano-Wolf
cwf default

rwolf2 (reg bodyfat_diff eight, r) ///
       (reg pulse_diff eight, r)   ///
       (reg waist_diff eight, r)   ///
       (reg bmi_diff eight, r)     ///
       (reg weight_diff eight, r)  ///
       (reg sbp_diff eight, r)     ///
       (reg dbp_diff eight, r),    ///
       indepvars(eight, eight, eight, eight, eight, eight, eight) ///
       holm reps(`B') graph nodots

* ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
clear all
set seed 121316
// Consider K=10 depdendent variables
local K=10

qui set obs 100
gen treat = runiform()>0.5
foreach k of numlist 1(1)`K' {
    gen y`k' = 2 + 0*treat + rnormal()
    qui reg y`k' treat        
    dis "p-value of test `k' is: " normal(abs(_b[treat]/_se[treat]))
}

* ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
clear all
set seed 1213

local S = 5000
local K = 10

// Consider K=10 depdendent variables
local reject`K' = 0
local prop`K'   = 0
local prop2`K'  = 0
// For a given number of variables K, run the simulation S times
forvalues s = 1/`S' {
    qui set obs 100
    gen treat = runiform()>0.5
    local rejectAny = 0
    foreach k of numlist 1(1)`K' {
        gen y`k' = 2 + 0*treat + rnormal()
        qui reg y`k' treat        
        if abs(_b[treat]/_se[treat])>invnormal(0.975) {
            local ++reject`K'
            local ++rejectAny
        }
    }
    // Count if at least 1 or at least 2 nulls rejected
    if `rejectAny'>0 local ++prop`K'
    if `rejectAny'>1 local ++prop2`K'        
    clear
}

// Calculate key proportions
local mtr = string(`reject`K''/(`K'*`S'), "%04.3f")
local ptr = string(`prop`K''/`S', "%04.3f")
local p2r = string(`prop2`K''/`S', "%04.3f")

// Display results of tests
dis "Total Tests Rejected: `reject`K''"
dis "Mean Tests Rejected: `mtr'"
dis "Proprtion 1 or more rejections: `ptr'"
dis "Proprtion 2 or more rejections: `p2r'"

* ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
clear all
set seed 1213

local S = 5000

set obs 20
gen numvars    = .
gen propreject = .
gen prejectAny = .

//Loop through, varying the number of total outcomes (K below) from 1-20
foreach K of numlist 1(1)20 {
    preserve
    clear
    local reject`K' = 0
    local prop`K'   = 0
    // For a given number of variables K, run the simulation S times
    forvalues s = 1/`S' {
        qui set obs 100
        gen treat = runiform()>0.5
        local rejectAny = 0
        foreach k of numlist 1(1)`K' {
            gen y`k' = 2 + 0*treat + rnormal()
            qui reg y`k' treat        
            if abs(_b[treat]/_se[treat])>invnormal(0.975) {
                local ++reject`K'
                local ++rejectAny
            }
        }
        // Count if rejecting any hypothesis
        if `rejectAny'>0 local ++prop`K'
        clear
    }
    restore
    qui replace numvars = `K' in `K'
    qui replace propreject = `reject`K''/(`K'*`S') in `K'
    qui replace prejectAny =  `prop`K''/`S' in `K'
}

* ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
twoway connected propreject numvars ///
  ||   connected prejectAny numvars, ///
  ytitle("Proportion rejected hypotheses") ///
  xtitle("Number of variables in class") ///
  scheme(stcolor) ylabel(, format(%03.1f)) ///
  legend(order(1 "Proportion of all hypotheses" ///
               2 "Proportion at least 1 rejection") pos(6))

* ---- Indexes and Dimension Reduction
set seed 1213
set obs 1000
local r = 0.9
#delimit ;
mat corr =
   (1,`r',`r',`r',`r',`r',`r',`r',`r',`r' \
    `r',1,`r',`r',`r',`r',`r',`r',`r',`r' \
    `r',`r',1,`r',`r',`r',`r',`r',`r',`r' \
    `r',`r',`r',1,`r',`r',`r',`r',`r',`r' \
    `r',`r',`r',`r',1,`r',`r',`r',`r',`r' \
    `r',`r',`r',`r',`r',1,`r',`r',`r',`r' \
    `r',`r',`r',`r',`r',`r',1,`r',`r',`r' \
    `r',`r',`r',`r',`r',`r',`r',1,`r',`r' \
    `r',`r',`r',`r',`r',`r',`r',`r',1,`r' \
    `r',`r',`r',`r',`r',`r',`r',`r',`r',1 );
#delimit cr

drawnorm u1 u2 u3 u4 u5 u6 u7 u8 u9 u10, corr(corr) 

gen Treat = runiform()>0.5
foreach num of numlist 1(1)9 {
    gen y`num' = 0*Treat + u`num'
}
gen y10 = 0.5*Treat + u10
gen y11 = 0.5*Treat + rnormal()

* ---- Indexes and Dimension Reduction
// Generate Anderson's Index
gen control = Treat==0
swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 y10, normby(control) generate(AndersonIndex)

// Generate Principal component
pca y1 y2 y3 y4 y5 y6 y7 y8 y9 y10 
predict PCIndex, score

// Generate summary index
egen SumIndex  = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 y10)

reg AndersonIndex Treat, robust
reg SumIndex      Treat, robust
reg PCIndex       Treat, robust

* ---- Indexes and Dimension Reduction
// Generate Anderson's Index
swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 y11, normby(control) generate(AndersonIndex2)

// Generate Principal component
pca y1 y2 y3 y4 y5 y6 y7 y8 y9 y11
predict PCIndex2, score

// Generate summary index
egen SumIndex2  = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 y11)

reg AndersonIndex2 Treat
reg SumIndex2      Treat
reg PCIndex2       Treat

* ---- Indexes and Dimension Reduction
clear all
local S = 500
set obs `S'

//Generate empty variables to hold t-statistics from each simulation
foreach index in Anderson PC Sum {
    gen `index'A_t  = .
    gen `index'B_t = .
    gen `index'C_t = .
    gen `index'D_t = .
}

// Run S simulation testing for real impacts depending on correlational structure
forvalues s=1/`S' {
    preserve
    clear
    qui set obs 1000
    local r = 0.9
    #delimit ;
    mat corr =
       (1,`r',`r',`r',`r',`r',`r',`r',`r',`r' \
        `r',1,`r',`r',`r',`r',`r',`r',`r',`r' \
        `r',`r',1,`r',`r',`r',`r',`r',`r',`r' \
        `r',`r',`r',1,`r',`r',`r',`r',`r',`r' \
        `r',`r',`r',`r',1,`r',`r',`r',`r',`r' \
        `r',`r',`r',`r',`r',1,`r',`r',`r',`r' \
        `r',`r',`r',`r',`r',`r',1,`r',`r',`r' \
        `r',`r',`r',`r',`r',`r',`r',1,`r',`r' \
        `r',`r',`r',`r',`r',`r',`r',`r',1,`r' \
        `r',`r',`r',`r',`r',`r',`r',`r',`r',1 );
    #delimit cr
    drawnorm u1 u2 u3 u4 u5 u6 u7 u8 u9 u10, corr(corr) 
    gen treat = runiform()<0.5

    // generate outcome variables: y`num' is null effect, yr`num' is non-null effect
    foreach num of numlist 1(1)10 {
        gen y`num'  = 1 + 0*treat   + u`num'
        gen yr`num' = 1 + 0.5*treat + u`num'
    }
    gen yr11 = 1+0.5*treat + rnormal()

    gen control = treat==0

    **Anderson Index
    swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 y10,  normby(control) generate(AndersonIndexA)
    swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 yr10, normby(control) generate(AndersonIndexB)
    swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 yr11, normby(control) generate(AndersonIndexC)
    swindex yr1 yr2 yr3 yr4 yr5 yr6 yr7 yr8 yr9 yr10, normby(control) generate(AndersonIndexD)

    **1st Principal Component
    qui pca y1 y2 y3 y4 y5 y6 y7 y8 y9 y10 
    qui predict PCIndexA, score
    qui pca y1 y2 y3 y4 y5 y6 y7 y8 y9 yr10
    qui predict PCIndexB, score
    qui pca y1 y2 y3 y4 y5 y6 y7 y8 y9 yr11
    qui predict PCIndexC, score
    qui pca yr1 yr2 yr3 yr4 yr5 yr6 yr7 yr8 yr9 yr10
    qui predict PCIndexD, score

    **Summary Index
    egen SumIndexA = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 y10 )
    egen SumIndexB = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 yr10)
    egen SumIndexC = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 yr11)
    egen SumIndexD = rowtotal(yr1 yr2 yr3 yr4 yr5 yr6 yr7 yr8 yr9 yr10)

    foreach index in Anderson PC Sum {
        qui reg `index'IndexA treat
        local `index'IA = _b[treat]/_se[treat]
        qui reg `index'IndexB treat
        local `index'IB = _b[treat]/_se[treat]    
        qui reg `index'IndexC treat
        local `index'IC = _b[treat]/_se[treat]
        qui reg `index'IndexD treat
        local `index'ID = _b[treat]/_se[treat]
    }
    restore
    foreach index in Anderson PC Sum {
        qui replace `index'A_t = ``index'IA' in `s'
        qui replace `index'B_t = ``index'IB' in `s'
        qui replace `index'C_t = ``index'IC' in `s'
        qui replace `index'D_t = ``index'ID' in `s'
    }
}

* ---- Indexes and Dimension Reduction
// Set standard graphing options
local hopts xtitle("{it:t}-statistic") ylabel(, format(%3.1f)) 
local fopts range(-3 3) lcolor(red) lpattern(solid) legend(off) xlabel(-3(1)11) 

// Generate graphs
twoway hist AndersonA_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist AndersonB_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist AndersonC_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist AndersonD_t, `hopts' ///
|| function y=normalden(x), `fopts'

* ---- Indexes and Dimension Reduction
// Generate graphs for principal components
twoway hist PCA_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist PCB_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist PCC_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist PCD_t, `hopts' ///
|| function y=normalden(x), `fopts'

* ---- Indexes and Dimension Reduction
// Generate graphs for summary index
twoway hist SumA_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist SumB_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist SumC_t, `hopts' ///
|| function y=normalden(x), `fopts'

twoway hist SumD_t, `hopts' ///
|| function y=normalden(x), `fopts'
