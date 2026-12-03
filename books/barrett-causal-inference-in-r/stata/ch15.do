* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 15 --
* missingness and measurement (ch15.do). Reads the simulations written by
* ch15_missingness_measurement.py.
clear all
do cir_setup.do
parity_open ch15

circsv ch15_me1 sim
regress y x_measured
pex ex15_1
correlate x x_measured
pnum ex15_1c cor r(rho)
circsv ch15_me2 sim
regress y b c d e
pex ex15_2
circsv ch15_me3 sim
gen double ixc = exposure*confounder
regress outcome exposure confounder ixc
pex ex15_3
gen double ixm = exposure*conf_mis
regress outcome exposure conf_mis ixm
pex ex15_4

* missing data under five DAGs
capture program drop fitstats
program define fitstats
    args id miss target
    preserve
    gen double posted_60 = posted/60
    if "`miss'" != "" {
        if "`target'" == "actual" quietly replace actual = . if `miss' == 1
        else {
            quietly replace posted_60 = . if `miss' == 1
            quietly replace posted = . if `miss' == 1
        }
    }
    quietly ci means actual
    local out actual_est `r(mean)' actual_lo `r(lb)' actual_hi `r(ub)'
    quietly ci means posted
    local out `out' posted_est `r(mean)' posted_lo `r(lb)' posted_hi `r(ub)'
    quietly regress actual posted_60
    local b = _b[posted_60]
    local h = invttail(e(df_r), 0.025)*_se[posted_60]
    pnum `id' `out' coef_est `b' coef_lo `=`b' - `h'' coef_hi `=`b' + `h''
    restore
end
circsv ch15_missing sim
fitstats ex15_5
fitstats ex15_6 m1 actual
fitstats ex15_7 m2 actual
fitstats ex15_8 m3 actual
fitstats ex15_9 m2 posted
fitstats ex15_10 m3 posted

* regression calibration and regression imputation
sd all
gen double pxh = wait_minutes_posted_avg*wait_hour
regress wait_minutes_actual_avg wait_minutes_posted_avg wait_hour park_extra_magic_morning ///
    park_temperature_high park_close regular value pxh
pex ex15_11
predict double calib, xb
gen double impute = cond(missing(wait_minutes_actual_avg), calib, wait_minutes_actual_avg)
keep if wait_hour == 9
logit park_extra_magic_morning park_temperature_high park_close regular value
predict double ps, pr
gen double w_ate = cond(park_extra_magic_morning, 1/ps, 1/(1 - ps))
regress calib park_extra_magic_morning [aweight = w_ate]
local c = _b[park_extra_magic_morning]
regress impute park_extra_magic_morning [aweight = w_ate]
pnum ex15_12 calibrated `c' imputed _b[park_extra_magic_morning]

parity_close
