* Greene, Econometric Analysis (8th ed.), Chapter 10 (ch10.do).
clear all
do gr_setup.do
parity_open ch10

* 10.1 Grunfeld SUR: firms 1 2 3 4 8
grload F10.4
keep FIRM YEAR I F C
reshape wide I F C, i(YEAR) j(FIRM)
local eqs
foreach j in 1 2 3 4 8 {
    local eqs `eqs' (I`j' F`j' C`j')
}
foreach j in 1 2 3 4 8 {
    quietly regress I`j' F`j' C`j'
    matrix b = e(b)
    matrix V = e(V)
    file write pfile "sec10_1_ols,I`j'_F`j'," %21.0g (b[1,1]) "," %21.0g (sqrt(V[1,1])) _n
    file write pfile "sec10_1_ols,I`j'_C`j'," %21.0g (b[1,2]) "," %21.0g (sqrt(V[2,2])) _n
    file write pfile "sec10_1_ols,I`j'__cons," %21.0g (b[1,3]) "," %21.0g (sqrt(V[3,3])) _n
}
file write pfile "sec10_1_ols,_N,20," _n
sureg `eqs'
pall sec10_1_sur
sureg `eqs', isure
pall sec10_1_isur

* 10.2 Klein Model I, 2SLS and LIML
grload F10.3
tsset YEAR
generate double P1 = L.P
generate double X1 = L.X
generate double W = WP + WG
generate A = YEAR - 1931
drop if missing(P1)
ivregress 2sls C P1 (P W = G T WG A K1 X1), small
pex sec10_2_c_2sls
ivregress 2sls I P1 K1 (P = G T WG A X1), small
pex sec10_2_i_2sls
ivregress 2sls WP X1 A (X = G T WG K1 P1), small
pex sec10_2_w_2sls
ivregress liml C P1 (P W = G T WG A K1 X1), small
pex sec10_2_c_liml
ivregress liml I P1 K1 (P = G T WG A X1), small
pex sec10_2_i_liml
ivregress liml WP X1 A (X = G T WG K1 P1), small
pex sec10_2_w_liml

* 10.3 three-stage least squares
reg3 (C P P1 W) (I P P1 K1) (WP X X1 A), endog(P W X) exog(G T WG)
pall sec10_3

* 10.4 Berndt and Wood's translog cost shares (Table F10.2): K, L and E
* shares (M dropped; prices relative to Pm impose homogeneity) with the
* symmetry restrictions across equations; two-step and iterated SUR
grload F10.2
foreach p in k l e {
    generate double lp`p' = ln(P`p' / Pm)
}
constraint 1 [K]lpl = [L]lpk
constraint 2 [K]lpe = [E]lpk
constraint 3 [L]lpe = [E]lpl
sureg (K lpk lpl lpe) (L lpk lpl lpe) (E lpk lpl lpe), constraints(1/3)
pall sec10_4_translog_sur
sureg (K lpk lpl lpe) (L lpk lpl lpe) (E lpk lpl lpe), constraints(1/3) isure tolerance(1e-13) iterate(10000)
pall sec10_4_translog_isur

parity_close
