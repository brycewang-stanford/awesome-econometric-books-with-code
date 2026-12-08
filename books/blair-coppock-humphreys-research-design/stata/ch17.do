* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 17 (ch17.do).
do rd_setup.do
parity_open ch17

* Declaration 17.1: audit experiment
import delimited using "$sim/d17_1.csv", clear asdouble
regress y z if sim == 1, vce(hc2)
pex ex17_1
pdiag ex17_1_diag, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)

* Declaration 17.2: Z x D interaction
import delimited using "$sim/d17_2.csv", clear asdouble
generate double zd = z * d
regress y z d zd if sim == 1, vce(hc2)
pex ex17_2
pdiag ex17_2_diag, cmd(regress y z d zd) opts(vce(hc2)) term(zd) inq(inq)

* Declaration 17.3: list experiment, difference in means
import delimited using "$sim/d17_3.csv", clear asdouble
dimwelch y_list z if sim == 1
pex ex17_3
pdiag ex17_3_diag, cmd(dimwelch y_list z) term(z) inq(inq)

* Declaration 17.4: list against direct question
import delimited using "$sim/d17_4.csv", clear asdouble
pdiag ex17_4_list, cmd(regress y_list z) opts(vce(hc2)) term(z) inq(inq)
pdiag ex17_4_direct, cmd(regress y_direct) opts(vce(hc2)) term(_cons) inq(inq)

* Declaration 17.5: conjoint AMCEs, CR1 by subject
import delimited using "$sim/d17_5.csv", clear asdouble
regress choice i.gender i.party i.region if sim == 1, vce(cluster subject)
pex ex17_5
local F regress choice i.gender i.party i.region
pdiag ex17_5_genderwoman, cmd(`F') opts(vce(cluster subject)) term(1.gender) inq(inq_genderwoman)
pdiag ex17_5_partyright, cmd(`F') opts(vce(cluster subject)) term(1.party) inq(inq_partyright)
pdiag ex17_5_regionsouth, cmd(`F') opts(vce(cluster subject)) term(1.region) inq(inq_regionsouth)
pdiag ex17_5_regioneast, cmd(`F') opts(vce(cluster subject)) term(2.region) inq(inq_regioneast)
pdiag ex17_5_regionwest, cmd(`F') opts(vce(cluster subject)) term(3.region) inq(inq_regionwest)

* Declaration 17.6: trust game
import delimited using "$sim/d17_6.csv", clear asdouble
pdiag ex17_6_trusting, cmd(regress invested) opts(vce(hc2)) term(_cons) inq(inq_t)
pdiag ex17_6_trustworthy, cmd(regress returned) opts(vce(hc2)) term(_cons) inq(inq_w)

parity_close
