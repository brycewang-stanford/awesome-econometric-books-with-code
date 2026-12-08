* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 7 (ch07.do).
do rd_setup.do
parity_open ch07

* Declaration 7.1: superpopulation, population and sample means
import delimited using "$sim/d7_1.csv", clear asdouble
quietly summarize y, meanonly
scalar pm = r(mean)
quietly summarize y if s == 1, meanonly
pnum ex7_1 superpopulation_mean 1 population_mean pm sample_mean r(mean)

parity_close
