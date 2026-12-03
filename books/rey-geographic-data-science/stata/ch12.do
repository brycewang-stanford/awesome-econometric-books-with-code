* Rey, Arribas-Bel and Wolf, Chapter 12 -- spatial feature engineering (ch12.do).
* Reads the listings and the points of interest in California Albers
* coordinates (airbnb_albers.csv, pois_albers.csv), which
* ch12_feature_engineering.py writes to $gds, and computes the distances itself.
clear all
do gds_setup.do
parity_open ch12

import delimited using "$gds/pois_albers.csv", clear asdouble
mata: P = st_data(., ("x", "y"))
import delimited using "$gds/airbnb_albers.csv", clear asdouble
mata:
X = st_data(., ("x", "y"))
b = st_data(., "bedrooms")
n = rows(X)
poi = J(n, 1, 0); c5 = J(n, 1, 0); s5 = J(n, 1, 0); cr = J(n, 1, 0); sr = J(n, 1, 0)
for (i = 1; i <= n; i++) {
    d2 = (X[., 1] :- X[i, 1]):^2 + (X[., 2] :- X[i, 2]):^2
    in5 = d2 :<= 500^2
    in1 = d2 :<= 1000^2
    in5[i] = 0
    in1[i] = 0
    rg = in1 :* (1 :- in5)
    c5[i] = sum(in5); s5[i] = in5' * b
    cr[i] = sum(rg); sr[i] = rg' * b
    poi[i] = sum(((P[., 1] :- X[i, 1]):^2 + (P[., 2] :- X[i, 2]):^2) :<= 500^2)
}
a5 = s5 :/ (c5 + (c5 :== 0))
ar = sr :/ (cr + (cr :== 0))
st_numscalar("psum", sum(poi)); st_numscalar("pmean", mean(poi)); st_numscalar("pmax", max(poi)); st_numscalar("pzero", sum(poi :== 0))
st_numscalar("links", sum(c5)); st_numscalar("cmax", max(c5)); st_numscalar("isl", sum(c5 :== 0)); st_numscalar("rlinks", sum(cr))
st_numscalar("m5", mean(a5)); st_numscalar("mr", mean(ar)); st_numscalar("l0", a5[1]); st_numscalar("l1", a5[2]); st_numscalar("l2", a5[3])
end
pnum sec12_2_poi sum psum mean pmean max pmax zero pzero
pnum sec12_3_band links links max cmax islands isl ring_links rlinks
pnum sec12_3_avg mean_500 m5 mean_500_1k mr l0 l0 l1 l1 l2 l2

parity_close
