* Cryer and Chan (2nd ed.), Chapter 14 -- Estimating the spectrum (ch14.do).
* The simulated series are drawn by ch14_spectral_estimation.py (run it first).
* pspec: the Mata port of spec.pgram (tsa_mvspec.do); TSA's spec() removes the
* mean and does not detrend (nodetrend demean) and does not taper by default.
* The AR orders are those sp.periodogram(method="ar") picks by AIC.
clear all
do tsa_setup.do
do tsa_mvspec.do
parity_open ch14

* Exhibit 14.9 -- tapered spectra of the variable star
tsaload star
pspec star, id(ex14_9_star_t0) nodetrend demean
pspec star, id(ex14_9_star_t10) nodetrend demean taper(.1)
pspec star, id(ex14_9_star_t20) nodetrend demean taper(.2)
pspec star, id(ex14_9_star_t50) nodetrend demean taper(.5)

* Exhibits 14.10-14.14 -- simulated series
simload ch14_ar1
* Exhibits 14.1-14.2 -- flat Daniell kernels, m = 5 and m = 15
pspec y, id(ex14_1_daniell5) nodetrend demean spans(11) daniell
pspec y, id(ex14_2_daniell15) nodetrend demean spans(31) daniell
parspec y, id(ex14_10_ar1_ar) order(1)
pnum ex14_10_ar1_ar order 1
simload ch14_ar2
pspec y, id(ex14_11_ar2_s9) nodetrend demean spans(9)
pspec y, id(ex14_11_ar2_s15) nodetrend demean spans(15)
simload ch14_arma
pspec y, id(ex14_13_arma_s22) nodetrend demean spans(22)
pspec y, id(ex14_13_arma_s44) nodetrend demean spans(44)

* Exhibits 14.20-14.24 -- robot, river flow, milk
tsaload robot
pspec robot, id(ex14_21_robot) nodetrend demean spans(7 7) taper(.1)
parspec robot, id(ex14_21_robot_ar) order(7)
pnum ex14_21_robot_ar order 7
tsaload flow
generate double lf = ln(flow)
pspec lf, id(ex14_23_flow) nodetrend demean spans(7 7)
parspec lf, id(ex14_23_flow_ar) order(26)
pnum ex14_23_flow_ar order 26
tsaload milk
pspec milk, id(ex14_24_milk) spans(3 3)

* Exhibit 14.26 -- euphonium and trombone, standardized
foreach s in euph tbone {
    tsaload `s'
    quietly summarize `s'
    generate double z = (`s' - r(mean)) / r(sd)
    pspec z, id(ex14_26_`s') nodetrend demean spans(11 11)
}

parity_close
