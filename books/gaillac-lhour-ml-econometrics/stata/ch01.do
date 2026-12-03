* Gaillac and L'Hour, Chapter 1 -- logit classifier and ROC curve (Figure 1.1).
* The draws are written by ch01_introduction.py (the book's seed and calls).
clear
do gl_setup.do
parity_open ch01

import delimited using "$gl/sim/ch01_train.csv", clear asdouble
logit y x1-x15
pex sec1_1_logit
estimates store m

import delimited using "$gl/sim/ch01_test.csv", clear asdouble
estimates restore m
predict double p, pr
roctab y p
file write pfile "sec1_1_auc,est," %21.0g (r(area)) "," %21.0g (r(se)) _n

parity_close
