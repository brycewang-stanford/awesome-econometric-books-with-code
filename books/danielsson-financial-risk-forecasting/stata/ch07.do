* Daníelsson, Financial Risk Forecasting, Chapter 7 (ch07.do).
* The random draws are NumPy's, written by python frf_data.py to $sim.
clear all
do frf_setup.do
parity_open ch07

* Listing 7.5: bond price
clear
set obs 10
gen double yield = .
local j = 0
foreach v in 5.00 5.69 6.09 6.38 6.61 6.79 6.94 7.07 7.19 7.30 {
    local ++j
    quietly replace yield = `v' in `j'
}
gen double cc = 0.07*10
replace cc = cc + 10 in 10
gen double disc = cc/((1+yield/100)^_n)
quietly summarize disc
scalar P = r(sum)
psc ex7_5_bond P
mkmat yield cc, matrix(B)

* Listings 7.7-7.9: simulated bond prices
foreach s in 8 50000 {
    use "$sim/bond`s'.dta", clear
    gen double SP = 0
    forvalues i = 1/10 {
        quietly replace SP = SP + B[`i',2]/((1+(B[`i',1]+r)/100)^`i')
    }
    quietly summarize SP
    quietly replace SP = SP - (r(mean) - P)
    if `s' == 8 {
        forvalues i = 1/8 {
            pnum ex7_9_bond_sim8 sp`i' SP[`i']
        }
    }
    else {
        quietly summarize SP
        pnum ex7_9_bond_sim mean r(mean) sd r(sd) min r(min) max r(max)
    }
}

* Listings 7.11-7.13: Black-Scholes, analytical and simulated
bss 40 50 0.05 0.2 0.5
pnum ex7_11_bs Call r(call) Put r(put) Delta_Call r(dcall) Delta_Put r(dput) Gamma r(gamma)
use "$sim/bs.dta", clear
gen double fsim = max(50*exp(0.05*0.5)*exp(ysim) - 40, 0)*exp(-0.05*0.5)
quietly summarize fsim
psc ex7_13_bs_sim r(mean)

* Listings 7.17-7.21: simulated VaR of a stock, an option, a portfolio
use "$sim/var.dta", clear
local k = 100000
scalar sig = sqrt(0.01^2*250)
gen double Psim = 100*exp(ysim)
gen double q = Psim - 100
sort q
psc ex7_17_var -q[`k']
bss 100 100 0.05 sig 0.25
scalar f_call = r(call)
bsvars s1 100 Psim 0.05 sig 0.25-1/365
replace q = s1call - f_call
sort q
psc ex7_19_opt_var -q[`k']
bss 110 100 0.05 sig 0.25
scalar f2_put = r(put)
bsvars s2 110 Psim 0.05 sig 0.25-1/365
replace q = s1call + s2put + Psim - f_call - f2_put - 100
sort q
psc ex7_21_port -q[`k']

* Listings 7.23-7.27: two assets, with and without an option
use "$sim/two.dta", clear
gen double P1 = 100*exp(y1)
gen double P2 = 50*exp(y2)
gen double q = P1 + P2 - 150
sort q
psc ex7_25_two_asset -q[`k']
bss 50 50 0.05 sig 0.25
scalar f_call = r(call)
bsvars s 50 P2 0.05 sig 0.25-1/365
replace q = scall + P1 - f_call - 100
sort q
psc ex7_27_two_asset_opt -q[`k']

parity_close
