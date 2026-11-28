* Wooldridge, Introductory Econometrics (7e), Chapter 7 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch07.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch07

* Example 7.1
bcuse wage1, clear nodesc
regress wage female educ exper tenure
pex ex7_1
regress wage female
pex ex7_1_simple

* Example 7.5
regress lwage female educ exper expersq tenure tenursq
pex ex7_5

* Example 7.6
gen marrmale = (1 - female) * married
gen marrfem  = female * married
gen singfem  = female * (1 - married)
regress lwage marrmale marrfem singfem educ exper expersq tenure tenursq
pex ex7_6
lincom marrfem - singfem
psc ex7_6_lincom r(estimate)
regress lwage i.female##i.married educ exper expersq tenure tenursq
pex ex7_6_inter

* Example 7.10
gen femeduc = female * educ
regress lwage female educ femeduc exper expersq tenure tenursq
pex ex7_10
test female femeduc
psc ex7_10_f r(F)

* Example 7.2
bcuse gpa1, clear nodesc
regress colGPA PC hsGPA ACT
pex ex7_2
regress colGPA PC
pex ex7_2_simple

* Example 7.3
bcuse jtrain, clear nodesc
regress hrsemp grant lsales lemploy if year == 1988
pex ex7_3

* Example 7.4
bcuse hprice1, clear nodesc
regress lprice llotsize lsqrft bdrms colonial
pex ex7_4

* Example 7.8
bcuse lawsch85, clear nodesc
gen r61_100 = rank > 60 & rank <= 100
regress lsalary top10 r11_25 r26_40 r41_60 r61_100 LSAT GPA llibvol lcost
pex ex7_8
test LSAT GPA llibvol lcost
psc ex7_8_f r(F)

* Example 7.11
bcuse mlb1, clear nodesc
regress lsalary years gamesyr bavg hrunsyr rbisyr runsyr fldperc allstar ///
    black hispan blckpb hispph
pex ex7_11
test black hispan blckpb hispph
psc ex7_11_f r(F)

* Section 7.4: Chow test, spring term of gpa3
bcuse gpa3, clear nodesc
gen femsat    = female * sat
gen femhsperc = female * hsperc
gen femtothrs = female * tothrs
regress cumgpa female sat hsperc tothrs femsat femhsperc femtothrs if spring == 1
pex sec7_4
test female femsat femhsperc femtothrs
psc sec7_4_chow r(F)
test femsat femhsperc femtothrs
psc sec7_4_slopes r(F)

* Section 7.5: LPM for labor force participation
bcuse mroz, clear nodesc
regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6
pex sec7_5_lpm
regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6, vce(robust)
pex sec7_5_lpm_robust

* Example 7.12: LPM for arrests
bcuse crime1, clear nodesc
gen arr86 = narr86 > 0
regress arr86 pcnv avgsen tottime ptime86 qemp86
pex ex7_12
regress arr86 pcnv avgsen tottime ptime86 qemp86, vce(robust)
pex ex7_12_robust
regress arr86 pcnv avgsen tottime ptime86 qemp86 black hispan
pex ex7_12_race

* Section 7.6: job training and earnings
bcuse jtrain98, clear nodesc
regress earn98 train
pex sec7_6_simple
regress earn98 train earn96 educ age married
pex sec7_6_controls

parity_close
