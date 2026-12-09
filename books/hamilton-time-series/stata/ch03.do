* Hamilton, Time Series Analysis, Chapter 3 (RcompHam94 p50.R): theoretical
* autocorrelations of MA and AR processes (parmaw.ado: psi-weights from arima
* with fixed coefficients and irf, rho(h) = sum psi_j psi_(j+h) / sum psi_j^2).
clear all
do ham_setup.do
parity_open ch03

parmaw ex3_50_ma1, ma(.8) lags(19) what(acf)
parmaw ex3_50_ma4, ma(-.6 .5 -.5 .3) lags(19) what(acf)
parmaw ex3_50_ar08, ar(.8) lags(19) what(acf) steps(1000)
parmaw ex3_50_arm08, ar(-.8) lags(19) what(acf) steps(1000)

parity_close
