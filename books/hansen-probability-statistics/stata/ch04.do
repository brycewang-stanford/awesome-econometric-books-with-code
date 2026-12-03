* Hansen, Probability and Statistics for Economists, Chapter 4 (ch04.do):
* the numbers behind Figures 4.3, 4.7, 4.8 and 4.10-4.12.
clear all
do hps_setup.do
parity_open ch04

cpsload
local N = _N

* Figure 4.3: joint cdf
local j = 0
foreach x in 10 20 30 40 50 60 {
    foreach y in 0 10 20 30 40 50 {
        local ++j
        quietly count if wage <= `x' & experience <= `y'
        pnum ex4_3_joint_cdf F`j' r(N)/`N'
    }
}

* Figures 4.7, 4.10, 4.11, 4.12: kernel sums in Mata
mata:
w = st_data(., "wage")
x = st_data(., "experience")
n = rows(w)
n6 = n^(-1/6)
hw = 1.1*sqrt(variance(w))*n6
he = 1.5*sqrt(variance(x))*n6
f = J(1, 0, .)
for (i = 1; i <= 4; i++) {
    for (j = 0; j <= 4; j++) {
        f = f, mean(normalden((x :- 10*j)/he) :* normalden((w :- 10*i)/hw))/hw/he
    }
}
st_matrix("F47", f)
st_matrix("BW47", (hw, he))
hw2 = 0.9*sqrt(variance(w))*n6
f = J(1, 0, .)
xs = (0, 8, 20)
for (i = 1; i <= 3; i++) {
    k = normalden((x :- xs[i])/he)
    for (j = 1; j <= 4; j++) {
        f = f, mean(k :* normalden((w :- 10*j)/hw2))/hw2/mean(k)
    }
}
st_matrix("F410", f)
hm = 2*sqrt(variance(x))*n6
hv = 4*sqrt(variance(x))*n6
m = J(1, 11, .)
v = J(1, 11, .)
for (i = 0; i <= 10; i++) {
    k = normalden((x :- 5*i)/hm)
    m[i + 1] = sum(k :* w)/sum(k)
    k = normalden((x :- 5*i)/hv)
    m1 = sum(k :* w)/sum(k)
    v[i + 1] = sum(k :* w:^2)/sum(k) - m1^2
}
st_matrix("M411", m)
st_matrix("V412", v)
end
pvec ex4_7_joint_density f F47
pnum ex4_7_bw h_wage BW47[1,1] h_exp BW47[1,2]
pvec ex4_10_cond_density f F410
pvec ex4_11_nw m M411
pvec ex4_12_nw v V412

* Figure 4.8: cdf and density given education
capture program drop bwnrd0
program define bwnrd0, rclass
    syntax varname [if]
    marksample touse
    quietly summarize `varlist' if `touse'
    local sd = r(sd)
    local n = r(N)
    pq7 `varlist' 0.75 if `touse'
    local q3 = r(q)
    pq7 `varlist' 0.25 if `touse'
    local iqr = `q3' - r(q)
    return scalar bw = 0.9*min(`sd', `iqr'/1.34)*`n'^(-0.2)
end
local jc = 0
local jd = 0
matrix PTS = (5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60)
foreach pair in "12 2.5" "16 2" "18 2" "20 1" {
    gettoken e adj : pair
    quietly count if education == `e'
    local ne = r(N)
    forvalues x = 0(10)80 {
        local ++jc
        quietly count if education == `e' & wage <= `x'
        pnum ex4_8_cond_cdf F`jc' r(N)/`ne'
    }
    bwnrd0 wage if education == `e'
    gen byte sel = education == `e'
    kdat wage, bw(`=`adj'*r(bw)') kernel(gaussian) at(PTS) gen(D) touse(sel)
    drop sel
    forvalues k = 1/12 {
        local ++jd
        pnum ex4_8_cond_density f`jd' D[`k',1]
    }
}

* Figures 4.11, 4.12 by education
gen double edc = cond(education <= 8, 8, education)
regress wage ibn.edc, noconstant
pex ex4_11_means
local j = 0
levelsof edc, local(levs)
foreach e of local levs {
    local ++j
    quietly summarize wage if edc == `e'
    pnum ex4_12_vars v`j' r(Var)
}

parity_close
