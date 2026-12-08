* Cameron, Analysis of Economics Data (2022)
* Chapter 6 -- the least squares estimator (aed_ch06.do).
* Before this do-file: python ch06_least_squares.py (writes the three
* generated samples to $dd/csv/ch06_samples.csv).
clear all
do aed_setup.do
parity_open ch06

* --- 6.1 five generated observations
use "$dd/AED_GENERATEDDATA.DTA", clear
psumm sec6_1_summ x Eygivenx u y
regress y x
pex sec6_1_reg
pfit sec6_1_fit

* --- 6.2 three samples of 30 (draws from Python)
import delimited using "$dd/csv/ch06_samples.csv", clear asdouble
forvalues j = 1/3 {
    regress y`j' x`j'
    pex sec6_2_reg`j'
}

* --- 6.3 400 generated samples and 400 Census samples
use "$dd/AED_GENERATEDREGRESSIONS.DTA", clear
psumm sec6_3_generated slope seslope intercept seintercept rsquared numobs
use "$dd/AED_CENSUSREGRESSIONS.DTA", clear
psumm sec6_3_census slope seslope intercept seintercept numobs

parity_close
