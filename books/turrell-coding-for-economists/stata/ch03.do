* Coding for Economists -- regression (ch03.do).
clear all
do tc_setup.do
parity_open ch03

* Star Wars
import delimited using "$tc/starwars.csv", varnames(1) asdouble clear
regress mass height
pex sec3_1_sw
regress mass height if strpos(name, "Jabba") == 0
pex sec3_2_no_jabba
regress mass height, vce(hc2)
pex sec3_3_hc2
keep if !missing(homeworld, mass, height, species) & homeworld != "" & species != ""
encode homeworld, gen(hw)
encode species, gen(sp)
regress mass height, vce(cluster hw)
pex sec3_4_crv1
reghdfe mass height, noabsorb vce(cluster hw sp)
pex sec3_5_twoway

* mtcars
import delimited using "$tc/mtcars.csv", varnames(1) asdouble clear
regress mpg i.cyl hp
pex sec3_6_cyl
regress mpg ibn.cyl hp, noconstant
pex sec3_7_cyl_nocons
gen lnhp = ln(hp)
regress mpg lnhp
pex sec3_8_log
gen ashp = asinh(hp)
regress mpg ashp
pex sec3_9_asinh
gen hp2 = hp^2
regress mpg hp hp2
pex sec3_10_poly
regress mpg c.hp##c.disp
pex sec3_11_inter
regress mpg c.hp#c.disp
pex sec3_12_only_inter

* iris: sw() and csw()
import delimited using "$tc/iris.csv", varnames(1) asdouble clear
rename (sepal_length sepal_width petal_length petal_width) (y x1 x2 x3)
regress y x1
pex sec3_14_sw1
regress y x2
pex sec3_14_sw2
regress y x3
pex sec3_14_sw3
regress y x1
pex sec3_15_csw1
regress y x1 x2
pex sec3_15_csw2
regress y x1 x2 x3
pex sec3_15_csw3

* cigarettes: IV and OLS with state and year effects, clustered by year
import delimited using "$tc/CigarettesSW.csv", varnames(1) asdouble clear
encode state, gen(st)
gen lpacks = ln(packs)
gen lrprice = ln(price/cpi)
gen lrincome = ln(income/population/cpi)
ivreghdfe lpacks lrincome (lrprice = taxs), absorb(year st) cluster(year) small
* coefficients only: the clustered standard errors are zero by construction
matrix b = e(b)
file write pfile "sec3_16_iv,lrprice," %21.0g (b[1, "lrprice"]) ",0" _n
file write pfile "sec3_16_iv,lrincome," %21.0g (b[1, "lrincome"]) ",0" _n
file write pfile "sec3_16_iv,_N," %21.0g (e(N)) "," _n
reghdfe lpacks lrprice lrincome, absorb(year st) vce(cluster year)
matrix b = e(b)
file write pfile "sec3_17_cigs_ols,lrprice," %21.0g (b[1, "lrprice"]) ",0" _n
file write pfile "sec3_17_cigs_ols,lrincome," %21.0g (b[1, "lrincome"]) ",0" _n
file write pfile "sec3_17_cigs_ols,_N," %21.0g (e(N)) "," _n

* one million workers, state and firm effects
import delimited using "$tc/hdfe_sim.csv", varnames(1) asdouble clear
reghdfe y exog_0 exog_1, absorb(state_id firm_id) vce(cluster state_id)
pex sec3_13_hdfe

parity_close
