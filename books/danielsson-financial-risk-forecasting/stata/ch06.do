* Daníelsson, Financial Risk Forecasting, Chapter 6 (ch06.do).
clear all
do frf_setup.do
parity_open ch06

* Listing 6.3: Black-Scholes, X=90, P=100, r=0.05, sigma=0.2, T=0.5
bss 90 100 0.05 0.2 0.5
pnum ex6_3 Call r(call) Put r(put) Delta_Call r(dcall) Delta_Put r(dput) Gamma r(gamma)

parity_close
