* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 3 (ch03.do).
clear all
do bh_setup.do
parity_open ch03

* 3.2.1 Dirichlet MLE of the bookmakers' implied probabilities (Mata optimize)
import delimited using "$app/DataOddsLIVvsMAN.csv", clear asdouble case(preserve)
gen double i1 = 1/home
gen double i2 = 1/draw
gen double i3 = 1/away
gen double s = i1 + i2 + i3
forvalues j = 1/3 {
    gen double p`j' = i`j'/s
}
mata:
P = st_data(., ("p1", "p2", "p3"))
ml = mean(log(P))
nb = rows(P)
void dirll(todo, la, ml, nb, v, g, H) {
    a = exp(la)
    v = nb*(lngamma(sum(a)) - sum(lngamma(a)) + sum((a :- 1) :* ml))
}
S = optimize_init()
optimize_init_evaluator(S, &dirll())
optimize_init_argument(S, 1, ml)
optimize_init_argument(S, 2, nb)
optimize_init_params(S, J(1, 3, 0))
optimize_init_conv_ptol(S, 1e-14)
optimize_init_conv_vtol(S, 1e-15)
optimize_init_conv_nrtol(S, 1e-12)
la = optimize(S)
a0 = exp(la)
y = (2, 2, 1)
an = a0 + y
y0 = (2, 0, 3)
m0 = sum(y0)
lpred = lngamma(m0+1) + lngamma(sum(an)) - lngamma(sum(an)+m0) + sum(lngamma(an+y0) - lngamma(an) - lngamma(y0 :+ 1))
lml = lngamma(sum(a0)) - lngamma(sum(a0)+sum(y)) + sum(lngamma(a0+y) - lngamma(a0))
st_matrix("A", (a0, optimize_result_value(S)))
st_matrix("B", (an[1]/sum(an), an[2]/sum(an), lml, exp(lpred)))
end
matrix colnames A = a_liv a_draw a_man loglik
matrix colnames B = post_mean_liv post_mean_draw log_ml pred_y0
pmat ex3_2 A
pmat ex3_2_pred B

* 3.3 electricity demand, conjugate normal-inverse-gamma prior (closed form)
import delimited using "$app/Utilities.csv", clear asdouble case(preserve)
keep if Electricity != 0
gen double ly = ln(Electricity)
gen double one = 1
local xs lnpriceelect indsocio1 indsocio2 altitude nrooms householdmem children lnincome
capture confirm variable lnpriceelect
if _rc local xs LnPriceElect IndSocio1 IndSocio2 Altitude Nrooms HouseholdMem Children Lnincome
mata:
void nigconj(string scalar yv, string scalar xv, real scalar c0, real scalar a0, real scalar d0,
          bn, Bn, an, dn, lml) {
    y = st_data(., yv)
    X = st_data(., xv)
    n = rows(X); k = cols(X)
    Bn = invsym(I(k)/c0 + X'X)
    bn = Bn*(X'y)
    dn = d0 + y'y - bn'*invsym(Bn)*bn
    an = a0 + n
    lml = (n/2)*log(1/pi()) + (a0/2)*log(d0) - (an/2)*log(dn) + 0.5*(ln(det(Bn)) - k*ln(c0)) + lngamma(an/2) - lngamma(a0/2)
}
end
mata:
nigconj("ly", "one `xs'", 1000, .001, .001, bn=., Bn=., an=., dn=., lml=.)
sd = sqrt(diagonal(Bn)*dn/(an-2))
s2m = dn/2/(an/2-1)
s2sd = sqrt((dn/2)^2/((an/2-1)^2*(an/2-2)))
st_matrix("b", (bn[2..rows(bn)]', s2m, bn[1]))
st_matrix("s", (sd[2..rows(sd)]', s2sd, sd[1]))
x0 = (1, ln(.15), 1, 0, 0, 2, 3, 1, ln(500))
st_matrix("P", (x0*bn, dn*(1 + x0*Bn*x0')/an, an))
end
local names `xs' sigma2 _cons
forvalues j = 1/10 {
    local nm : word `j' of `names'
    file write pfile "ex3_3,`nm'," %21.0g (b[1,`j']) "," %21.0g (s[1,`j']) _n
}
file write pfile "ex3_3,_N," %21.0g (_N) "," _n
matrix colnames P = location scale dof
pmat ex3_3_pred P

* log marginal likelihoods for seven prior scales, with and without the price
local drop lnpriceelect LnPriceElect
local xs2 : list xs - drop
local j 0
foreach c0 in 1 1e3 1e6 1e10 1e12 1e15 1e20 {
    local ++j
    mata: nigconj("ly", "one `xs'", `c0', .001, .001, bn=., Bn=., an=., dn=., l1=.); st_numscalar("l1", l1)
    mata: nigconj("ly", "one `xs2'", `c0', .001, .001, bn=., Bn=., an=., dn=., l2=.); st_numscalar("l2", l2)
    pnum ex3_3_lml lml_full`j' l1 lml_noprice`j' l2 log_bf`j' l1-l2
}

parity_close
