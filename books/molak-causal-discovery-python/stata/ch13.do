* Molak, Causal Inference and Discovery in Python, Chapter 13 (ch13.do).
clear all
do cd_setup.do
parity_open ch13

* 13.1 the partial-correlation tests behind PC: Fisher's z,
* p = 2*normal(-|atanh(r)|*sqrt(N - k - 3)) with k conditioning variables
import delimited using "$sim/ch13_pqrs.csv", clear asdouble
correlate p q
scalar rpq = r(rho)
scalar ppq = 2*normal(-abs(atanh(r(rho)))*sqrt(r(N) - 3))
pcorr s p r
matrix PC = r(p_corr)
scalar rps = PC[1,1]
scalar pps = 2*normal(-abs(atanh(PC[1,1]))*sqrt(r(N) - 4))
pcorr s q r
matrix PC = r(p_corr)
scalar rqs = PC[1,1]
scalar pqs = 2*normal(-abs(atanh(PC[1,1]))*sqrt(r(N) - 4))
pcorr p q r
matrix PC = r(p_corr)
pnum ex13_1 r_PQ rpq p_PQ ppq r_PS_R rps p_PS_R pps r_QS_R rqs p_QS_R pqs r_PQ_R PC[1,1]

* 13.2 LiNGAM weights = least squares on the earlier variables
import delimited using "$sim/ch13_lingam.csv", clear asdouble
regress c a b
scalar ca = _b[a]
scalar cb = _b[b]
regress d a b c
pnum ex13_2 c_a ca c_b cb d_a _b[a] d_b _b[b] d_c _b[c]

parity_close
