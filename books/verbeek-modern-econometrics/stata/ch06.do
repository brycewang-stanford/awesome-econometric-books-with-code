* Verbeek, A Guide to Modern Econometrics, Chapter 6 (ch06.do).
clear all
do vb_setup.do
parity_open ch06

* Figure 6.1: the urn, 44 red balls in 100 draws
set obs 100
generate byte y = _n <= 44
logit y
pex ex6_1
pnum ex6_1_p p invlogit(_b[_cons]) ll e(ll)

parity_close
