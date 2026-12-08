* Train, Discrete Choice Methods with Simulation, Chapter 4 (ch04.do):
* Exercise 2, nested logit on the HC data.
clear all
do dcm_setup.do
parity_open ch04

import delimited using "$csv/HC.csv", clear asdouble
gen id = _n
reshape long ich_ och_, i(id) j(alt) string
rename (ich_ och_) (ich och)
gen chosen = depvar == alt
sort id alt
gen cooling = inlist(alt, "gcc", "ecc", "erc", "hpc")
gen room = inlist(alt, "erc", "er")
replace icca = 0 if !cooling
replace occa = 0 if !cooling
gen inc_room = income * room
gen inc_cooling = income * cooling
gen int_cooling = cooling
encode alt, gen(a)
local X ich och icca occa inc_room inc_cooling int_cooling
* nlogit's default convergence criteria stop short of the maximum in (c)
* (log likelihood -180.0230663 against -180.0230628, lambda 1.3635 against
* 1.3621): tighter tolerances throughout.
local tight tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-10)
local T ich ich och och icca icca occa occa inc_room inc_room inc_cooling inc_cooling int_cooling int_cooling

* logit (all lambda = 1)
clogit chosen `X', group(id)
pex ex4_2
scalar ll_cl = e(ll)

* (a) nests cooling / other, one lambda
nlogitgen type = a(cooling: gcc | ecc | erc | hpc, other: gc | ec | er)
constraint 1 [/type]cooling_tau = [/type]other_tau
nlogit chosen `X' || type:, base(cooling) || a:, noconstant case(id) `tight' constraints(1)
ptcase ex4_1 `T' lambda /type:cooling_tau
scalar ll1 = e(ll)
psc ex4_1_t (_b[/type:cooling_tau]-1)/_se[/type:cooling_tau]
psc ex4_2_lr 2*(ll1-ll_cl)

* (d) a lambda for each nest
nlogit chosen `X' || type:, base(cooling) || a:, noconstant case(id) `tight'
ptcase ex4_5 `T' lambda:cooling /type:cooling_tau lambda:other /type:other_tau
psc ex4_5_lr 2*(e(ll)-ll1)

* (c) nests central / room, one lambda
nlogitgen type2 = a(central: ec | ecc | gc | gcc | hpc, room: er | erc)
constraint 2 [/type2]central_tau = [/type2]room_tau
nlogit chosen `X' || type2:, base(central) || a:, noconstant case(id) `tight' constraints(2)
ptcase ex4_3 `T' lambda /type2:central_tau
scalar ll2 = e(ll)
psc ex4_3_t (_b[/type2:central_tau]-1)/_se[/type2:central_tau]
psc ex4_3_lr 2*(ll2-ll_cl)
pnum ex4_4_ll ll1 ll1 ll2 ll2

* (e) three nests, heat pump alone (a degenerate branch: its tau drops out)
nlogitgen type3 = a(n1: gcc | ecc | erc, n2: hpc, n3: gc | ec | er)
constraint 3 [/type3]n1_tau = [/type3]n3_tau
nlogit chosen `X' || type3:, base(n1) || a:, noconstant case(id) `tight' constraints(3)
ptcase ex4_6 `T' lambda /type3:n1_tau
psc ex4_6_ll e(ll)

parity_close
