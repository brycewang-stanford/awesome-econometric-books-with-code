* Ding, Chapter 17 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch17
program define evalue, rclass
    args rr
    return scalar e = `rr' + sqrt(`rr' * (`rr' - 1))
end

* 17.3 smoking and lung cancer: csi gives the risk ratio and its CI
csi 397 51 78557 108778
scalar rr = r(rr)
scalar se = sqrt(1/397 + 1/51 - 1/(397 + 78557) - 1/(51 + 108778))
scalar lo = exp(ln(rr) - 1.96 * se)
scalar hi = exp(ln(rr) + 1.96 * se)
evalue rr
scalar e1 = r(e)
evalue lo
pnum sec17_3_smoking rr rr lower lo upper hi evalue e1 evalue_lower r(e)

* 17.4.2 NCHS 2003
use "$dd/NCHS2003.dta", clear
logit PTbirth ageabove35 mar smoking drinking somecollege hispanic black nativeamerican asian
pex sec17_4_logit
scalar orr = exp(_b[ageabove35])
scalar olo = exp(_b[ageabove35] - 1.96 * _se[ageabove35])
evalue orr
scalar e1 = r(e)
evalue olo
pnum sec17_4_evalue odds_ratio orr lower olo evalue e1 evalue_lower r(e)
parity_close
