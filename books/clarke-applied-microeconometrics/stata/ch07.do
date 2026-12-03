* Clarke, Applied Microeconometrics, Chapter 7 -- power and multiple hypotheses (ch07.do)
* The author's Stata code. Changes, all marked: the Romano-Wolf bootstrap
* samples and the data of the two single-draw examples are read from the
* draws ch07_multiple_hypothesis_testing.py writes (run it first); the
* loop over K = 1, ..., 20 (a million regressions) is left out; graphs are
* left out; results are exported for tools/compare.py.
clear all
set maxvar 12000
do cl_setup.do
parity_open ch07

* -- power
local s1=(1+(350-1)*0.109)/(32*350)
local s0=(1+(350-1)*0.109)/(33*350)
local SE = sqrt(2.456^2*(`s0'+`s1'))
pnum ex7_1_power se `SE' power normal(0.571/`SE'-invnormal(0.975)) mde (invnormal(0.8)+invnormal(0.975))*`SE'
clear
set obs 51
gen effect = (_n-1)/50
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
mkmat power_y* if mod(_n-1, 5)==0, matrix(P)
pvec ex7_1_power_curves p P
local SEind = sqrt(2.456^2/22750)
gen powerNoCluster = normal(effect/`SEind'-invnormal(0.975))
matrix N = (4*(invnormal(0.8)+invnormal(0.975))^2/(0.4^2/2.456^2), ///
            4*(invnormal(0.8)+invnormal(0.975))^2/(0.3^2/2.456^2), ///
            4*(invnormal(0.8)+invnormal(0.975))^2/(0.2^2/2.456^2), ///
            4*(invnormal(0.8)+invnormal(0.975))^2/(0.1^2/2.456^2))
pvec ex7_1_sample_size n N
local SE_04 = sqrt(2.456^2/1184)
local SE_03 = sqrt(2.456^2/2104)
local SE_02 = sqrt(2.456^2/4734)
local SE_01 = sqrt(2.456^2/18938)
gen power_04 = normal(effect/`SE_04'-invnormal(0.975))
gen power_03 = normal(effect/`SE_03'-invnormal(0.975))
gen power_02 = normal(effect/`SE_02'-invnormal(0.975))
gen power_01 = normal(effect/`SE_01'-invnormal(0.975))
mkmat powerNoCluster power_04 power_03 power_02 power_01 if mod(_n-1, 5)==0, matrix(P2)
pvec ex7_1_power_n p P2

* -- Charness and Gneezy (2009)
use "$cl/Charness_Gneezy_2009", clear
replace bmi2 = . if bmi2==0
drop bmi_diff
drop if one==1
local vars bodyfat pulse weight bmi waist sbp dbp
foreach var in `vars' {
    gen `var'_diff = `var'1-`var'3
}
matrix pvalues = J(7,4,.)
local vars bodyfat pulse waist bmi weight sbp dbp
local j = 1
foreach var in `vars' {
    qui reg `var'_diff eight, robust
    pex ex7_2_`var'
    matrix results = r(table)
    matrix pvalues[`j',1] = results[4,1]
    local ++j
}
foreach num of numlist 1(1)7 {
    matrix pvalues[`num',2]=min(pvalues[`num',1]*7,1)
}
local prev = 0
foreach num of numlist 1(1)7 {
    local m = 8-`num'
    matrix pvalues[`num',3]=min(pvalues[`num',1]*`m',1)
    local current = pvalues[`num',3]
    if `current'<`prev' {
        local current = `prev'
        matrix pvalues[`num',3] = `prev'
    }
    local prev = `current'
}
matrix P3 = pvalues[1..7, 1..3]
pvec ex7_2_pvalues p P3

* Romano-Wolf by hand. book: preserve / bsample / ... / restore; here the
* shared bootstrap samples bs1..bs5000 as frequency weights
local B=5000
merge 1:1 _n using "$sim/ch07_rw_boot.dta", nogen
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
foreach var in `vars' {
    qui reg `var'_diff eight, robust
    local beta_`var' = _b[eight]
    local t_`var'    = _b[eight]/_se[eight]
}
forvalues b=1/`B' {
    quietly {
        foreach var in `vars' {
            reg `var'_diff eight [fw=bs`b'], robust
            local t = abs((_b[eight]-`beta_`var'')/_se[eight])
            frame bstraps: replace `var' = `t' in `b'
        }
    }
}
cwf bstraps
egen null_bodyfat = rowmax(bodyfat pulse waist bmi weight sbp dbp)
egen null_pulse   = rowmax(pulse waist bmi weight sbp dbp)
egen null_waist   = rowmax(waist bmi weight sbp dbp)
egen null_bmi     = rowmax(bmi weight sbp dbp)
egen null_weight  = rowmax(weight sbp dbp)
egen null_sbp     = rowmax(sbp dbp)
gen null_dbp      = dbp
local prev = 0
local j = 1
foreach var in `vars' {
    count if abs(null_`var')>abs(`t_`var'')
    local p = r(N)/`B'
    if `p'<`prev' local p = `prev'
    matrix pvalues[`j',4] = `p'
    local prev = `p'
    local ++j
}
matrix P4 = pvalues[1..7, 4]
pvec ex7_2_romano_wolf p P4
cwf default
set seed 121316
rwolf2 (reg bodyfat_diff eight, r) ///
       (reg pulse_diff eight, r)   ///
       (reg waist_diff eight, r)   ///
       (reg bmi_diff eight, r)     ///
       (reg weight_diff eight, r)  ///
       (reg sbp_diff eight, r)     ///
       (reg dbp_diff eight, r),    ///
       indepvars(eight, eight, eight, eight, eight, eight, eight) ///
       holm reps(`B') nodots
matrix RW = e(RW)
matrix list RW
local j = 1
foreach var in `vars' {
    psc ex7_2_rwolf_`var' RW[`j', 3]
    local ++j
}

* -- over-rejection: one draw (book: set seed 121316 / runiform / rnormal)
use "$sim/ch07_ten_outcomes.dta", clear
local K=10
matrix PH = J(1, `K', .)
foreach k of numlist 1(1)`K' {
    gen y`k' = 2 + 0*treat + e`k'
    qui reg y`k' treat
    matrix PH[1, `k'] = normal(abs(_b[treat]/_se[treat]))
}
pvec ex7_3_pvalues p PH

* -- 5,000 replications with K = 10 (Stata's own draws)
clear
set seed 1213
local S = 5000
local K = 10
local reject`K' = 0
local prop`K'   = 0
local prop2`K'  = 0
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
    if `rejectAny'>0 local ++prop`K'
    if `rejectAny'>1 local ++prop2`K'
    clear
}
psc ex7_3_mean_reject `reject`K''/(`K'*`S')
psc ex7_3_any_reject `prop`K''/`S'
psc ex7_3_two_reject `prop2`K''/`S'

* -- indices: one draw (book: set seed 1213 / drawnorm / runiform / rnormal)
clear
use "$sim/ch07_index.dta"
foreach num of numlist 1(1)10 {
    recast float u`num', force
}
foreach num of numlist 1(1)9 {
    gen y`num' = 0*Treat + u`num'
}
gen y10 = 0.5*Treat + u10
gen y11 = 0.5*Treat + e11
gen control = Treat==0
swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 y10, normby(control) generate(AndersonIndex)
pca y1 y2 y3 y4 y5 y6 y7 y8 y9 y10
predict PCIndex, score
egen SumIndex  = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 y10)
reg AndersonIndex Treat, robust
pex ex7_4_anderson
reg SumIndex      Treat, robust
pex ex7_4_sum
reg PCIndex       Treat, robust
pex ex7_4_pc
swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 y11, normby(control) generate(AndersonIndex2)
pca y1 y2 y3 y4 y5 y6 y7 y8 y9 y11
predict PCIndex2, score
egen SumIndex2  = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 y11)
reg AndersonIndex2 Treat
pex ex7_4_anderson2
reg SumIndex2      Treat
pex ex7_4_sum2
reg PCIndex2       Treat
pex ex7_4_pc2

* -- 500 replications of the four designs (Stata's own draws)
clear
set seed 121316
local S = 500
set obs `S'
foreach index in Anderson PC Sum {
    gen `index'A_t  = .
    gen `index'B_t = .
    gen `index'C_t = .
    gen `index'D_t = .
}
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
forvalues s=1/`S' {
    quietly {
        preserve
        clear
        set obs 1000
        drawnorm u1 u2 u3 u4 u5 u6 u7 u8 u9 u10, corr(corr)
        gen treat = runiform()<0.5
        foreach num of numlist 1(1)10 {
            gen y`num'  = 1 + 0*treat   + u`num'
            gen yr`num' = 1 + 0.5*treat + u`num'
        }
        gen yr11 = 1+0.5*treat + rnormal()
        gen control = treat==0
        swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 y10,  normby(control) generate(AndersonIndexA)
        swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 yr10, normby(control) generate(AndersonIndexB)
        swindex y1 y2 y3 y4 y5 y6 y7 y8 y9 yr11, normby(control) generate(AndersonIndexC)
        swindex yr1 yr2 yr3 yr4 yr5 yr6 yr7 yr8 yr9 yr10, normby(control) generate(AndersonIndexD)
        pca y1 y2 y3 y4 y5 y6 y7 y8 y9 y10
        predict PCIndexA, score
        pca y1 y2 y3 y4 y5 y6 y7 y8 y9 yr10
        predict PCIndexB, score
        pca y1 y2 y3 y4 y5 y6 y7 y8 y9 yr11
        predict PCIndexC, score
        pca yr1 yr2 yr3 yr4 yr5 yr6 yr7 yr8 yr9 yr10
        predict PCIndexD, score
        egen SumIndexA = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 y10 )
        egen SumIndexB = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 yr10)
        egen SumIndexC = rowtotal(y1 y2 y3 y4 y5 y6 y7 y8 y9 yr11)
        egen SumIndexD = rowtotal(yr1 yr2 yr3 yr4 yr5 yr6 yr7 yr8 yr9 yr10)
        foreach index in Anderson PC Sum {
            foreach d in A B C D {
                reg `index'Index`d' treat
                local `index'I`d' = _b[treat]/_se[treat]
            }
        }
        restore
        foreach index in Anderson PC Sum {
            foreach d in A B C D {
                replace `index'`d'_t = ``index'I`d'' in `s'
            }
        }
    }
}
foreach index in Anderson PC Sum {
    foreach d in A B C D {
        qui count if abs(`index'`d'_t) > 1.96
        psc ex7_5_reject_`index'`d' r(N)/`S'
    }
}

parity_close
