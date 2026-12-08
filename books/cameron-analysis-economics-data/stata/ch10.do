* Cameron, Analysis of Economics Data (2022)
* Chapter 10 -- data summary for multiple regression (aed_ch10.do).
* The do-file's "bathroom" is the abbreviation of bathrooms.
clear all
do aed_setup.do
parity_open ch10

use "$dd/AED_HOUSE.DTA", clear
local X size bedrooms bathrooms lotsize age monthsold
psumm sec10_1_summ price `X'
regress price bedrooms
pex sec10_2_bed
regress price bedrooms size
pex sec10_2_bedsize

* --- correlation matrix, lower triangle
correlate price `X'
matrix C = r(C)
forvalues i = 2/7 {
    forvalues j = 1/`=`i'-1' {
        pnum sec10_3_corr r`i'_`j' C[`i',`j']
    }
}

* --- 10.4-10.5 full regression and FWL
regress price `X'
pex sec10_4_full
regress size bedrooms bathrooms lotsize age monthsold
pex sec10_5_aux
predict double res_size, resid
regress price res_size
pex sec10_5_fwl

* --- 10.6 goodness of fit
regress price `X'
pfit sec10_6_fit
predict double pprice
correlate price pprice
pnum sec10_6_corr2 r2 r(rho)^2
quietly regress price `X'
estat ic
matrix S = r(S)
pnum sec10_6_ic ll S[1,3] AIC S[1,5] BIC S[1,6]

* --- 10.8 Table 10.4
regress price size bedrooms
pex sec10_8_reg
pfit sec10_8_fit

parity_close
