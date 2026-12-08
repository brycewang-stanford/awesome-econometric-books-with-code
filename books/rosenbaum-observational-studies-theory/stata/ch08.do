* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* Chapter 8: weighted rank statistics (ch08.do).  The Mata functions are in
* itos_setup.do.
clear all
do itos_setup.do
parity_open ch08

local wr "pval dev stat ex var"

* Table 8.1 (Gamma = 5) and Gamma = 1
import delimited using "$csv/aHDL.csv", clear asdouble
mata: y = colshape(st_data(., "hdl"), 4)
foreach ph in wilc quade u868 u878 {
    mata: st_matrix("R", itos_wgtrank(y, "`ph'", 5))
    pvec ex8_1_`ph' R `wr'
}
foreach ph in wilc quade u868 u878 {
    mata: st_matrix("R", itos_wgtrank(y, "`ph'", 1))
    pvec ex8_1_g1 R `ph'_pval `ph'_dev `ph'_stat `ph'_ex `ph'_var
}

* other values of Gamma
foreach c in "wilc 3.5 wilc35" "quade 3.5 quade35" "quade 4.5 quade45" "quade 4.6 quade46" ///
             "u868 5.4 u868_54" "u878 6 u878_6" {
    tokenize `c'
    mata: st_matrix("R", itos_wgtrank(y, "`1'", `2'))
    pvec ex8_2_gammas R `3'_pval `3'_dev
}
mata: st_matrix("R", itos_wgtrank(y, "brown", 4.7))
pvec ex8_2_brown R `wr'

* amplify: delta = (Gamma*Lambda - 1)/(Lambda - Gamma)
pnum ex8_2_amplify a35_8 (3.5*8-1)/(8-3.5) a46_8 (4.6*8-1)/(8-4.6) a54_8 (5.4*8-1)/(8-5.4) a6_8 (6*8-1)/(8-6)
forvalues l = 5/19 {
    pnum ex8_2_amplify a4_`l' (4*`l'-1)/(`l'-4)
}

* testing twice
mata: st_matrix("R", itos_wgtranktt(y, "wilc", "quade", 4.4))
pvec ex8_3_tt1 R pjoint cor12 dev1 dev2
mata: st_matrix("R", itos_wgtranktt(y, "u868", "u878", 5.9))
pvec ex8_3_tt2 R pjoint cor12 dev1 dev2
mata: st_matrix("R", itos_wgtranktt(y, "u878", "brown", 5.8))
pvec ex8_3_tt3 R pjoint cor12 dev1 dev2

* conditional test on aHDLe, columns (1,3,2,4)
import delimited using "$csv/aHDLe.csv", clear asdouble
mata: y = colshape(st_data(., "hdl"), 4)[., (1, 3, 2, 4)]
foreach c in "c665 u878 6.65" "c624 u868 6.24" "c528 quade 5.28" "c49 wilc 4.9" {
    tokenize `c'
    mata: st_matrix("R", itos_wgtrankc(y, "`2'", `3'))
    pvec ex8_5_`1' R pval dev used tied
}
* blocks with one individual at the maximum and one at the minimum
mata:
mx = rowmax(y); mn = rowmin(y)
nt = rowsum(y :== mx) + rowsum(y :== mn)
ynt = select(y, (nt :== 2) :& (mx :> mn))
st_matrix("R", (itos_wgtrankc(ynt, "u878", 6.65)[1..2], itos_wgtrankc(ynt, "wilc", 6.65)[1..2]))
end
pvec ex8_5_notie R u878_pval u878_dev wilc_pval wilc_dev

* Noether's test on the draws of itos_data.noether_draws
import delimited using "$csv/noether.csv", clear asdouble
mata: st_matrix("R", (itos_noether(st_data(., "y"), 0, 3), itos_noether(st_data(., "y"), 2/3, 3)))
pvec ex8_6_noether R f0_used f0_pos f0_pval f23_used f23_pos f23_pval

* Peri24and15: pairs of pairs (columns 1 and 3 treated); wgtRank as the
* help page writes it (column 1 treated), and gwgtRankC on the 1,212 pairs
import delimited using "$csv/Peri24and15.csv", clear asdouble
keep if pair == 1
mata: y = colshape(st_data(., "pd"), 4)
mata: st_matrix("R", (itos_wgtrank(y, "u878", 7)[1], itos_wgtrank(y, "u878", 5)[1], itos_wgtrank(y, "u878", 3)[1]))
pvec ex8_7_peri_w R g7_pval g5_pval g3_pval
mata: u = y[., (1, 2)] \ y[., (3, 4)]
mata: st_matrix("R", itos_wgtrankcw(u, itos_uweight(itos_rank(itos_range(u)) / rows(u), 20, 19, 20), 7)[1..2])
pvec ex8_7_peri_u R pval dev

parity_close
