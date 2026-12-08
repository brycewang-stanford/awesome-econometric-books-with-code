* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 5 -- Creating and changing variables: generate, replace, recode, egen.
* Each new variable is checked through its summarize line.
clear all
do kk_setup.do
parity_open ch05

use "$dd/data1", clear
mvdecode income, mv(0=.c)

generate age = 2020 - ybirth
generate double lnincome = ln(income)
generate men = sex == 1 if !missing(sex)
generate double incmen = income * men
recode edu (1 = 1) (2 = 2) (3 4 = 3) (5 = 4), generate(edu4)
generate agegroup = 1 if age < 30
replace agegroup = 2 if inrange(age, 30, 59)
replace agegroup = 3 if age >= 60 & !missing(age)
generate double rentsq = rent/size if rent > 0 & !missing(rent)
psumm sec5_1_gen age lnincome men incmen edu4 agegroup rentsq

* egen: statistics within groups and row functions
egen double hhmeaninc = mean(income), by(hid2020)
egen hhn = count(income), by(hid2020)
egen double meaninc_sex = mean(income), by(sex)
egen double medinc_emp = median(income), by(emp)
egen double sdinc_state = sd(income), by(state)
egen double totinc_hh = total(income), by(hid2020)
egen double zybirth = std(ybirth)
egen rankinc = rank(income)
egen double worrymean = rowmean(wor01-wor12)
egen nworry = anycount(wor01-wor12), values(1)
egen nmisswor = rowmiss(wor01-wor12)
egen neqp = anycount(eqpbas-eqpnrj), values(1)
egen sexemp = group(sex emp)
egen hhtag = tag(hid2020)
egen incq = cut(income), group(4)
egen inccut = cut(income), at(0 10000 30000 60000 500000)
psumm sec5_2_egen hhmeaninc hhn meaninc_sex medinc_emp sdinc_state totinc_hh zybirth rankinc worrymean nworry nmisswor neqp sexemp hhtag incq inccut

parity_close
