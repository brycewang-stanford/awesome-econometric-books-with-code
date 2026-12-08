* Targeted Learning in R (tlverse handbook), Chapter 10: linear-model mediation (added example).
do tl_setup.do
parity_open ch10
import delimited using "$tl/med.csv", clear asdouble varnames(1) case(preserve)
file open fn using "$tl/med_names.txt", read
file read fn names
file close fn
* covariate means
local k : word count `names'
matrix C = J(1, `k', .)
local j = 0
foreach v of local names {
    local ++j
    quietly summarize `v'
    matrix C[1, `j'] = r(mean)
}
quietly regress aged tr `names'
matrix b1 = e(b)
matrix V1 = e(V)
gen double traged = tr * aged
quietly regress whz tr aged traged `names'
matrix b2 = e(b)
matrix V2 = e(V)
mata:
b1 = st_matrix("b1"); V1 = st_matrix("V1"); b2 = st_matrix("b2"); V2 = st_matrix("V2"); c = st_matrix("C")
k = cols(c)
// mediator model: tr, covs (1..k), _cons; outcome: tr, aged, traged, covs, _cons
be0 = b1[k+2]; be1 = b1[1]; bec = b1[2..k+1]
th1 = b2[1]; th2 = b2[2]; th3 = b2[3]
m0 = be0 + bec * c'
nde = th1 + th3 * m0
nie = be1 * (th2 + th3)
g1n = J(1, k+2, 0); g2n = J(1, k+4, 0)
g1n[2..k+1] = th3 * c; g1n[k+2] = th3; g2n[1] = 1; g2n[3] = m0
g1i = J(1, k+2, 0); g2i = J(1, k+4, 0)
g1i[1] = th2 + th3; g2i[2] = be1; g2i[3] = be1
G = (g1n, g2n \ g1i, g2i \ g1n + g1i, g2n + g2i)
V = blockdiag(V1, V2)
S = sqrt(diagonal(G * V * G'))
st_numscalar("nde", nde); st_numscalar("nie", nie); st_numscalar("tot", nde + nie)
st_numscalar("snde", S[1]); st_numscalar("snie", S[2]); st_numscalar("stot", S[3])
end
pbse ex10_1 nde nde snde
pbse ex10_1 nie nie snie
pbse ex10_1 total tot stot _N
parity_close
