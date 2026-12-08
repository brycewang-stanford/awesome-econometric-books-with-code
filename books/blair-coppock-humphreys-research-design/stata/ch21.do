* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 21 (ch21.do).
* bonilla_tillery.csv is written by ch21_preanalysis.py (Zc: 0 general, 1 nationalism, 2 feminism, 3 intersectional).
do rd_setup.do
parity_open ch21

import delimited using "$csv/bonilla_tillery.csv", clear asdouble
regress blm_support i.zc, vce(hc2)
pex ex21_1

parity_close
