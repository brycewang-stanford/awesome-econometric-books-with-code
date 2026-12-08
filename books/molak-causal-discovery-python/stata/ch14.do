* Molak, Causal Inference and Discovery in Python, Chapter 14 (ch14.do).
clear all
do cd_setup.do
parity_open ch14

* 14.1 the conditional-independence tests behind FCI's skeleton
import delimited using "$sim/ch14_confounded.csv", clear asdouble
regress x q
scalar rxq = sign(_b[q])*sqrt(e(r2))
scalar pxq = 2*ttail(e(df_r), abs(_b[q]/_se[q]))
pcorr z y x
matrix PC = r(p_corr)
scalar rzy = PC[1,1]
scalar pzy = 2*ttail(r(df), abs(PC[1,1])*sqrt(r(df)/(1-PC[1,1]^2)))
regress z q
scalar rzq = sign(_b[q])*sqrt(e(r2))
scalar pzq = 2*ttail(e(df_r), abs(_b[q]/_se[q]))
pcorr y x q z
matrix PC = r(p_corr)
pnum ex14_1 r_XQ rxq p_XQ pxq r_ZY_X rzy p_ZY_X pzy r_ZQ rzq p_ZQ pzq r_XY_QZ PC[1,1]

parity_close
