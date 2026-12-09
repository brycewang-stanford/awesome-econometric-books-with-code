* Hamilton, Time Series Analysis, Chapter 1 (RcompHam94 p4.R, p5.R, p15.R):
* dynamic multipliers of difference equations = psi-weights (parmaw.ado: arima
* with fixed AR coefficients, then irf).
clear all
do ham_setup.do
parity_open ch01

* p. 4: first order, phi = .8, -.8, 1.1, -1.1
parmaw ex1_4_phi08, ar(.8) lags(18) what(psi)
parmaw ex1_4_phim08, ar(-.8) lags(18) what(psi)
parmaw ex1_4_phi11, ar(1.1) lags(18) what(psi)
parmaw ex1_4_phim11, ar(-1.1) lags(18) what(psi)

* p. 5: transitory and permanent change, phi = .8
parmaw ex1_5_transitory, ar(.8) lags(14) what(psi)
parmaw ex1_5_permanent, ar(.8) lags(14) what(cpsi)

* p. 15: second order
parmaw ex1_15_a, ar(.6 .2) lags(17) what(psi)
parmaw ex1_15_b, ar(.5 -.8) lags(17) what(psi)

parity_close
