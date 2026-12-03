* Hansen, Probability and Statistics for Economists, Chapter 2 (ch02.do):
* the numbers behind Figures 2.2 and 2.4-2.8.
clear all
do hps_setup.do
parity_open ch02

cpsload
local N = _N

* Figures 2.2, 2.4: pmf and cdf of education
local cum = 0
local j = 0
foreach y in 8 9 10 11 12 13 14 16 18 20 {
    local ++j
    if `y' == 8 quietly count if education <= 8
    else quietly count if education == `y'
    local p = r(N)/`N'
    local cum = `cum' + `p'
    pnum ex2_2_pmf p`j' `p'
    pnum ex2_4_cdf F`j' `cum'
}

* Figures 2.5, 2.6
local j = 0
forvalues x = 0(2)60 {
    local ++j
    quietly count if wage <= `x'
    pnum ex2_5_cdf F`j' r(N)/`N'
}
local j = 0
foreach x in 10 20 30 40 50 {
    local ++j
    quietly count if wage <= `x'
    pnum ex2_5_cdf10 F`j' r(N)/`N'
}
pq7 wage 0.25
local q25 = r(q)
pq7 wage 0.5
local q50 = r(q)
pq7 wage 0.75
pnum ex2_6_quartiles q25 `q25' q50 `q50' q75 r(q)

* Figures 2.7, 2.8: Gaussian kernel, bandwidth 2*bw.nrd0
capture program drop bwnrd0
program define bwnrd0, rclass
    * R's bw.nrd0 with type-7 quartiles
    args v
    quietly summarize `v'
    local sd = r(sd)
    local n = r(N)
    pq7 `v' 0.75
    local q3 = r(q)
    pq7 `v' 0.25
    local iqr = `q3' - r(q)
    return scalar bw = 0.9*min(`sd', `iqr'/1.34)*`n'^(-0.2)
end
bwnrd0 wage
local hw = 2*r(bw)
bwnrd0 lwage
local hl = 2*r(bw)
pnum ex2_7_bw h_wage `hw' h_lwage `hl'
matrix XW = (0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70)
kdat wage, bw(`hw') kernel(gaussian) at(XW) gen(FW)
pvec ex2_7_density f FW
matrix XL = (0, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6)
kdat lwage, bw(`hl') kernel(gaussian) at(XL) gen(FL)
pvec ex2_8_density f FL

parity_close
