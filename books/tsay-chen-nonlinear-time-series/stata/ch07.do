* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 7 (ch07.do).
* Gaussian hidden Markov models as Markov-switching means (regressions)
* with switching variances.
clear all
do nts_setup.do
parity_open ch07

* 7.2 S&P 500 monthly returns, 2 states (3 states: mswitch does not converge)
ldcsv sp500
mswitch dr ret, states(2) varswitch
pms ex7_2_sp500_hmm2 cons

* 7.2 Fama-French regression with 2 hidden states
ldcsv FF_example
mswitch dr y, switch(mkt_rf smb hml mom) varswitch
pms ex7_2_ff_hmm2 z1 z2 z3 z4 cons

parity_close
