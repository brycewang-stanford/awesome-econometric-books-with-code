* Békés and Kézdi, Chapter 10 -- multiple linear regression (ch10.do).
* After the authors' ch10-gender-earnings-multireg.do and ch10-hotels-multiple-reg.do.
clear all
do bk_setup.do
parity_open ch10

* ---- 10.1 gender and earnings
use "$bk/morg-2014-emp.dta", clear
keep if grade92>=44
keep if age>=24
keep if uhours>=20
generate female=sex==2
generate w = earnwke/uhours
generate lnw=ln(w)
foreach v in earnwke uhours w {
    quietly summarize `v', detail
    pnum ex10_1_tabstat mean_`v' r(mean) min_`v' r(min) p5_`v' r(p5) p50_`v' r(p50) p95_`v' r(p95) max_`v' r(max) N_`v' r(N)
}
regress lnw female, robust
pex ex10_1_reg1
regress lnw female age, robust
pex ex10_1_reg2
regress age female, robust
pex ex10_1_reg3
generate agesq = age^2
generate agecu = age^3
generate agequ = age^4
regress lnw female age agesq, robust
pex ex10_2_quad
regress lnw female age agesq agecu agequ, robust
pex ex10_2_quartic
generate ed_MA = grade92==44
generate ed_Profess = grade92==45
generate ed_PhD = grade92==46
regress lnw female ed_Profess ed_PhD, robust
pex ex10_2_educ
regress lnw female ed_MA ed_Profess, robust
pex ex10_2_educ2
generate fXage = female*age
regress lnw age if female==1, robust
pex ex10_3_women
regress lnw age if female==0, robust
pex ex10_3_men
regress lnw age female fXage, robust
pex ex10_3_pooled
generate fXagesq = female*agesq
generate fXagecu = female*agecu
generate fXagequ = female*agequ
regress lnw age agesq agecu agequ if female==1, robust
pex ex10_3_women4
regress lnw age agesq agecu agequ if female==0, robust
pex ex10_3_men4
regress lnw age agesq agecu agequ female fXage fXagesq fXagecu fXagequ, robust
pex ex10_3_pooled4

* ---- towards causal analysis: aged 40-60
keep if age>=40 & age<=60
encode class, gen(temp)
drop class
rename temp class
drop if class>=6
generate white = race==1
generate afram = race==2
generate asian = race==4
generate hisp  = ethnic>=1 & ethnic<=8
generate othernonw = white==0 & afram==0 & asian==0 & hisp==0
encode prcitshp, gen(a)
drop prcitshp
rename a prcitshp
generate nonUSborn = prcitshp==4 | prcitshp==5
generate edProf = grade92==45
generate edPhd = grade92==46
global DEMOG age afram hisp asian othernonw nonUSborn edProf edPhd
generate married = marital==1 | marital==2
generate divorced = marital==3 | marital==5 | marital==6
generate widowed = marital==4
generate child1 = chldpres==1
generate child2 = chldpres==2
generate child3 = chldpres==3
generate child4pl = chldpres>=4
encode stfips, gen(b)
drop stfips
rename b stfips
global FAMILY married divorced widowed child1 child2 child3 child4pl i.stfips
generate hours = uhours
generate fedgov = class==1
generate stagov = class==2
generate locgov = class==3
generate nonprof = class==5
encode ind02, gen(c)
drop ind02
rename c ind02
generate ind2dig = int(ind02/100)
generate occ2dig = int(occ2012/100)
generate union= (unioncov=="Yes" | unionmme=="Yes")
ptab ex10_4_union union
global WORK hours fedgov stagov locgov nonprof union i.ind2dig i.occ2dig
generate hourssq = hours^2
generate hourscu = hours^3
generate hoursqu = hours^4
regress lnw female, robust
pex ex10_4_m1
regress lnw female age edProf edPhd, robust
pex ex10_4_m2
regress lnw female $DEMOG $FAMILY $WORK, robust
pex ex10_4_m3
regress lnw female $DEMOG $FAMILY $WORK agesq agecu agequ hourssq hourscu hoursqu, robust
pex ex10_4_m4

* ---- 10.2 hotels
use "$bk/hotels-vienna.dta", clear
keep if stars >= 3 & stars <= 4
keep if accommodation_type == "Hotel"
drop if price > 600
keep if city_actual == "Vienna"
generate lnprice = ln(price)
mkspline distsp1 1 distsp2 4 distsp3 = distance
mkspline ratingsp1 3.5 ratingsp2 = rating
generate star35 = (stars == 3.5)
generate star4 = (stars == 4)
foreach v in price distance lnprice {
    quietly summarize `v', detail
    pnum ex10_5_tabstat mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) p25_`v' r(p25) p50_`v' r(p50) p75_`v' r(p75) max_`v' r(max) N_`v' r(N)
}
regress lnprice distance, robust
pex ex10_5_distance
regress lnprice rating, robust
pex ex10_5_rating
regress lnprice distance rating, robust
pex ex10_5_both
regress distance rating, robust
pex ex10_5_aux
regress lnprice distsp1 distsp2 distsp3 star35 star4 ratingsp1 ratingsp2, robust
pex ex10_6_full
predict lnprice_hat
predict lnprice_resid, residual
regress lnprice distsp1 distsp2 distsp3, robust
pex ex10_6_dist
sort lnprice_resid hotel_id
list hotel_id price lnprice_resid distance stars rating if _n <= 5
forvalues i = 1/5 {
    pnum ex10_6_deals id`i' hotel_id[`i']
}
forvalues i = 1/5 {
    pnum ex10_6_deals e`i' lnprice_resid[`i']
}

parity_close
