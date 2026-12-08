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

parity_close
