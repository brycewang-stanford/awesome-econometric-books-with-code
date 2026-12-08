* Zivot, Chapter 2 (ch02.do): normal and t areas, quantiles, Value-at-Risk.
clear all
do zcf_setup.do
parity_open ch02

pnum ex2_1_areas a1 normal(-2) a2 normal(2)-normal(-1) a3 normal(1)-normal(-1) a4 normal(2)-normal(-2) a5 normal(3)-normal(-3)
pnum ex2_1_general p1 normal((-0.5-0.01)/0.1) p2 normal((0-0.01)/0.1) p3 1-normal((0.5-0.01)/0.1) ///
    p4 1-normal((1-0.01)/0.1) q1 0.01+0.1*invnormal(0.01) q2 0.01+0.1*invnormal(0.05) ///
    q3 0.01+0.1*invnormal(0.95) q4 0.01+0.1*invnormal(0.99) p5 normal((-0.1-0.02)/0.1) p6 normal((-0.1-0.01)/0.05)

local args
local k = 0
foreach v in 1 2 5 10 60 100 {
    local ++k
    local args `args' q`k' invt(`v',0.01)
}
local args `args' q7 invnormal(0.01)
local k = 0
foreach v in 1 2 5 10 60 100 {
    local ++k
    local args `args' p`k' t(`v',-3)
}
pnum ex2_1_t `args' p7 normal(-3)

pnum ex2_1_var var01 -(0.05+0.10*invnormal(0.01))*10000 var05 -(0.05+0.10*invnormal(0.05))*10000 ///
    var01cc -(exp(0.05+0.10*invnormal(0.01))-1)*10000 var05cc -(exp(0.05+0.10*invnormal(0.05))-1)*10000

psc ex2_2_bvn binormal(1,1,0) - binormal(-1,1,0) - binormal(1,-1,0) + binormal(-1,-1,0)

pnum ex2_6_normal p1 1-normal((0.10-0.05)/0.10) p2 normal((-0.10-0.05)/0.10) ///
    p3 normal((0.15-0.05)/0.10)-normal((-0.05-0.05)/0.10) q1 0.05+0.10*invnormal(0.01) ///
    q2 0.05+0.10*invnormal(0.05) q3 0.05+0.10*invnormal(0.95) q4 0.05+0.10*invnormal(0.99)
scalar W0 = 100000
pnum ex2_6_var var05 W0*(0.04+0.09*invnormal(0.05)) var01 W0*(0.04+0.09*invnormal(0.01)) ///
    var05cc W0*(exp(0.04+0.09*invnormal(0.05))-1) var01cc W0*(exp(0.04+0.09*invnormal(0.01))-1) ///
    var05y W0*(exp(12*0.04+sqrt(12)*0.09*invnormal(0.05))-1) var01y W0*(exp(12*0.04+sqrt(12)*0.09*invnormal(0.01))-1)
scalar RA = (41.29-38.23)/38.23
scalar RC = (41.74-41.11)/41.11
scalar Rp = 0.8*RA + 0.2*RC
scalar Re = (1.3-1.5)/1.5
scalar Ruk = (45-40)/40
pnum ex2_6_returns RA RA RC RC rA ln(1+RA) rC ln(1+RC) RCtot (41.74+0.10-41.11)/41.11 DY 0.10/41.11 ///
    RAann (1+RA)^12-1 rAann ln((1+RA)^12) Rp Rp rp ln(1+Rp) Re Re Ruk Ruk Rus (58.5-60)/60 Rusd (1+Re)*(1+Ruk)-1

parity_close
