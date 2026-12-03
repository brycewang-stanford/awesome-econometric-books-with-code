* Hansen, Probability and Statistics for Economists, Chapter 18 (ch18.do):
* the EDF and empirical process of Figures 18.6 and 18.7, on the draws that
* hps_data.py saved (python hps_data.py writes them).
clear all
do hps_setup.do
parity_open ch18

import delimited using "$hps/sim/fig18_6.csv", varnames(1) asdouble clear

* the empirical process on the book's grid of 10001 points
mata:
u = sort(st_data(., "u"), 1)
z = sort(st_data(., "z"), 1)
n = rows(u)
a = (0::10000)/10000
xu = a
xz = a*8 :- 4
vu = J(10001, 1, .)
vz = J(10001, 1, .)
for (i = 1; i <= 10001; i++) {
    vu[i] = (sum(u :<= xu[i])/n - xu[i])*sqrt(n)
    vz[i] = (sum(z :<= xz[i])/n - normal(xz[i]))*sqrt(n)
}
imax = .; imin = .; w = .
maxindex(vu, 1, imax, w)
minindex(vu, 1, imin, w)
st_matrix("PU", (max(vu), min(vu), xu[imax[1]], xu[imin[1]]))
maxindex(vz, 1, imax, w)
minindex(vz, 1, imin, w)
st_matrix("PZ", (max(vz), min(vz), xz[imax[1]], xz[imin[1]]))
end
pnum ex18_6_process max PU[1,1] min PU[1,2] argmax PU[1,3] argmin PU[1,4]
pnum ex18_7_process max PZ[1,1] min PZ[1,2] argmax PZ[1,3] argmin PZ[1,4]

* one-sample Kolmogorov-Smirnov
ksmirnov u = u
pnum ex18_6_ks D_plus r(D_1) D_minus abs(r(D_2)) D r(D)
ksmirnov z = normal(z)
pnum ex18_7_ks D_plus r(D_1) D_minus abs(r(D_2)) D r(D)

parity_close
