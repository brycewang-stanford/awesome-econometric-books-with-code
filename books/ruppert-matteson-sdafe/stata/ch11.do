* Ruppert & Matteson, SDAFE 2e, Chapter 11 (ch11.do).
clear all
do sd_setup.do
parity_open ch11

import delimited using "$csv/bondprices.csv", clear asdouble case(preserve)
nl (price = 1000*exp(-{r=.04}*maturity)), nolog
pall ex11_1_bond

import delimited using "$csv/DefaultData.csv", clear asdouble case(preserve)
gen double freq2 = freq/100
gen double y = ln(freq2) if freq > 0
quietly regress y rating
pex ex11_2_bow
nl (freq2 = exp({b1=-5} + {b2=.5}*rating)), nolog
pall ex11_2_nls
gen double sfreq2 = sqrt(freq2)
nl (sfreq2 = exp({b1=-6}/2 + {b2=.5}*rating/2)), nolog
pall ex11_2_tbs

import delimited using "$csv/strips_dec95.csv", clear asdouble case(preserve)
sort T
gen double T2 = T^2
gen double T3 = T^3
gen double T4 = T^4
gen double S3 = cond(T > 15, (T-15)^3, 0)
nl (price = 100*exp(-{beta0=.03}*T - {beta1=0}*T2/2 - {beta2=0}*T3/3)), nolog eps(1e-12) iterate(1000)
pall ex11_3_quad
nl (price = 100*exp(-{beta0=.03}*T - {beta1=0}*T2/2 - {beta2=0}*T3/3 - {beta3=0}*T4/4)), nolog eps(1e-12) iterate(1000)
pall ex11_3_cubic
nl (price = 100*exp(-{beta0=.047}*T - {beta1=.0024}*T2/2 - {beta2=0}*T3/3 - {beta3=-.00007}*S3/3)), nolog eps(1e-12) iterate(1000)
pall ex11_3_spline

import delimited using "$csv/CreditCard.csv", clear asdouble case(preserve)
keep if age > 18
gen double card1 = card == "yes"
gen double lreports = ln(reports+1)
gen double lshare = ln(share)
gen double owneryes = owner == "yes"
quietly logit card1 lreports income lshare age owneryes dependents months
pex ex11_4_logit
foreach v in lreports income lshare dependents {
    quietly summarize `v'
    gen double `v'_c = `v' - r(mean)
}
quietly logit card1 lreports_c income_c lshare_c dependents_c
pex ex11_4_logit_c

import delimited using "$csv/Irates.csv", clear asdouble case(preserve)
gen double lag_r1 = r1[_n-1]
gen double delta_r1 = r1 - lag_r1
drop in 1
nl (delta_r1 = {a=.01}*({theta=5} - lag_r1)), nolog
pall ex11_5_ckls
predict double res, residuals
gen double res_sq = res^2
nl (res_sq = {A=.2}*lag_r1^{B=.5}), nolog
pall ex11_5_var
gen double sw = 1/sqrt(_b[/A]*lag_r1^_b[/B])
gen double sw_delta = sw*delta_r1
nl (sw_delta = sw*{a=.01}*({theta=5} - lag_r1)), nolog
pall ex11_5_wt

import delimited using "$csv/HousePrices.csv", clear asdouble case(preserve)
foreach v in driveway recreation fullbase gasheat aircon prefer {
    gen double `v'_y = `v' == "yes"
    drop `v'
    rename `v'_y `v'
}
local xs lotsize bedrooms bathrooms stories driveway recreation fullbase gasheat aircon garage prefer
quietly regress price `xs'
pex ex11_6_house
quietly boxcox price `xs', model(lhsonly) nolog
psc ex11_6_lambda _b[/theta]
gen double price_bc = (price^.5 - 1)/.5
quietly regress price_bc `xs'
pex ex11_6_house_sqrt
quietly logit aircon price lotsize bedrooms bathrooms stories driveway recreation fullbase gasheat garage prefer
pex ex11_6_aircon

parity_close
