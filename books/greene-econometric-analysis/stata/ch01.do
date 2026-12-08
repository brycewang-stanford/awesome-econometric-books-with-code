* Greene, Econometric Analysis (8th ed.), Chapter 1 (ch01.do).
clear all
do gr_setup.do
parity_open ch01

* 1.1 consumption and income, 2000-2009
grload F1.1
regress C X
pex sec1_1

* 1.2 average propensity to consume
generate double APC = C/X
regress APC X
pex sec1_2

parity_close
