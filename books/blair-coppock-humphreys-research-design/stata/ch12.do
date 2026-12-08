* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 12 (ch12.do).
do rd_setup.do
parity_open ch12

* Declaration 12.1: three arms assigned by village, CR1 (se_type = "stata")
import delimited using "$sim/d12_1.csv", clear asdouble
regress y i.z if sim == 1, vce(cluster villages)
pex ex12_1
pdiag ex12_1_personal, cmd(regress y i.z) opts(vce(cluster villages)) term(1.z) inq(inq_p)
pdiag ex12_1_social, cmd(regress y i.z) opts(vce(cluster villages)) term(2.z) inq(inq_s)

parity_close
