* Facure, Chapter 10 -- Matching (ch10.do).
clear all
do fb_setup.do
parity_open ch10

clear
input str1 sex drug days
M 1 5
M 1 5
M 1 5
M 1 5
M 1 5
M 0 8
W 1 2
W 0 4
W 1 2
W 0 4
end
encode sex, gen(sexf)
* StatsPAI lists the factor terms of a formula first
regress days i.sexf drug
pex ex10_1

fbcsv trainees.csv
summarize earnings if trainees == 1
local m1 = r(mean)
summarize earnings if trainees == 0
local naive = `m1' - r(mean)
* the first non-trainee of each age (file order), as drop_duplicates("age")
preserve
keep if trainees == 0
bysort age (unit): keep if _n == 1
keep age earnings
rename earnings earnings0
tempfile ctl
save `ctl'
restore
preserve
keep if trainees == 1
merge m:1 age using `ctl', keep(master match)
gen d = earnings - earnings0
summarize d
local att = r(mean)
restore
pnum ex10_2 naive `naive' att_first_match `att'
teffects nnmatch (earnings age) (trainees), atet nneighbor(1)
pex ex10_3

fbcsv medicine_impact_recovery.csv
foreach v in severity age sex {
    quietly summarize `v'
    replace `v' = (`v' - r(mean))/r(sd)
}
teffects nnmatch (recovery severity age sex) (medication), ate nneighbor(1) metric(euclidean)
pex ex10_4
teffects nnmatch (recovery severity age sex) (medication), ate nneighbor(1) metric(euclidean) ///
    biasadj(severity age sex)
pex ex10_6
* the book's correction by hand: OLS on the untreated (mu0) and the treated (mu1)
regress recovery severity age sex if medication == 0
predict mu0
regress recovery severity age sex if medication == 1
predict mu1
teffects nnmatch (recovery severity age sex) (medication), ate nneighbor(1) metric(euclidean) ///
    generate(nn)
* each unit's single match (no ties with three continuous features)
capture confirm variable nn2
if _rc == 0 display as error "ties in the matches"
gen double ymatch = recovery[nn1]
gen double mumatch = cond(medication == 1, mu0[nn1], mu1[nn1])
gen double d = cond(medication == 1, (recovery - ymatch) - (mu0 - mumatch), ///
                                     -((recovery - ymatch) - (mu1 - mumatch)))
summarize d
pnum ex10_5 ate_bias_corrected r(mean)

parity_close
