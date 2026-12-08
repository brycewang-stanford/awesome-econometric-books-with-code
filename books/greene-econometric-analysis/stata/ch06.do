* Greene, Econometric Analysis (8th ed.), Chapter 6 (ch06.do).
clear all
do gr_setup.do
parity_open ch06

* 6.1 airline costs with firm and year dummies
grload F6.1
generate double lnC = ln(C)
generate double lnQ = ln(Q)
generate double lnPF = ln(PF)
forvalues i = 2/6 {
    generate f`i' = I == `i'
}
forvalues t = 2/15 {
    generate t`t' = T == `t'
}
regress lnC f2-f6 t2-t15 lnQ lnPF LF
pex sec6_1
testparm f2-f6
psc sec6_1_firms r(F)
testparm t2-t15
psc sec6_1_years r(F)
regress lnC lnQ lnPF LF
pex sec6_1_pooled

* 6.2 Nerlove, 145 firms
grload F6.2
keep in 1/145
generate double lnC = ln(COST/FPRICE)
generate double lnQ = ln(OUTPUT)
generate double lnQ2 = 0.5*lnQ^2
generate double lnPL = ln(LPRICE/FPRICE)
generate double lnPK = ln(KPRICE/FPRICE)
regress lnC lnQ lnPL lnPK
pex sec6_2
nlcom 1/_b[lnQ]
pnum sec6_2_rts estimate r(b)[1,1] se sqrt(r(V)[1,1])
regress lnC lnQ lnQ2 lnPL lnPK
pex sec6_2_quad
nlcom exp((1-_b[lnQ])/_b[lnQ2])
pnum sec6_2_scale estimate r(b)[1,1] se sqrt(r(V)[1,1])

* 6.3 Solow
grload F6.4
generate double qa = Q/A
generate double lnqa = ln(qa)
generate double lnk = ln(K)
generate double invk = 1/K
regress qa lnk
pex sec6_3_lin_ln
regress qa invk
pex sec6_3_lin_inv
regress lnqa lnk
pex sec6_3_log_ln
regress lnqa invk
pex sec6_3_log_inv
generate post = YEAR >= 1943
regress lnqa i.post##c.lnk
testparm 1.post 1.post#c.lnk
psc sec6_3_chow r(F)

* 6.4 gasoline, break in 1974
grload F2.2
generate double lnG = ln(GASEXP/(POP*GASP))
generate double lninc = ln(INCOME)
generate double lnpg = ln(GASP)
generate double lnpnc = ln(PNC)
generate double lnpuc = ln(PUC)
generate post = YEAR >= 1974
regress lnG i.post##c.(lninc lnpg lnpnc lnpuc)
testparm 1.post 1.post#c.(lninc lnpg lnpnc lnpuc)
psc sec6_4_chow r(F)
regress lnG lninc lnpg lnpnc lnpuc if !post
pex sec6_4_early
matrix b1 = e(b)
matrix V1 = e(V)
regress lnG lninc lnpg lnpnc lnpuc if post
pex sec6_4_late
matrix d = b1 - e(b)
matrix W = d*invsym(V1 + e(V))*d'
psc sec6_4_wald W[1,1]

* 6.5 WHO 1997
grload F6.3
keep if YEAR == 1997
generate double lnCOMP = ln(COMP)
generate double lnHEXP = ln(HEXP)
generate double lnEDUC = ln(HC3)
generate double lnEDUC2 = lnEDUC^2
regress lnCOMP lnHEXP lnEDUC lnEDUC2
pex sec6_5
regress lnCOMP i.OECD##c.(lnHEXP lnEDUC lnEDUC2)
testparm 1.OECD 1.OECD#c.(lnHEXP lnEDUC lnEDUC2)
psc sec6_5_oecd r(F)

parity_close
