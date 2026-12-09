* Cryer and Chan (2nd ed.), Chapter 13 -- Spectral analysis (ch13.do).
* The cosine series is written by ch13_spectral.py (run it first).
clear all
do tsa_setup.do
do tsa_mvspec.do
parity_open ch13

simload ex13_2
ppgram y, id(ex13_2_pgram)

tsaload star
ppgram star, id(ex13_7_star)

* Exhibits 13.9-13.19 -- ARMA spectral densities (R's ARMAspec, sigma = 1):
* psdensity of the model held at the book's parameters (R's plus sign for MA)
armaat (-0.9, 1) ma(1)
ptspec ex13_9_ma1
armaat (-1, 0.6, 1) ma(1/2)
ptspec ex13_11_ma2
armaat (0.9, 1) ar(1)
ptspec ex13_12_ar1
armaat (1.5, -0.75, 1) ar(1/2)
ptspec ex13_14_ar2
armaat (0.5, -0.8, 1) ar(1) ma(1)
ptspec ex13_17_arma11
armaat (0.5, 0.9, 1) ar(1) mar(1,12)
ptspec ex13_18_sar
armaat (-0.4, -0.9, 1) ma(1) mma(1,12)
ptspec ex13_19_sma

parity_close
