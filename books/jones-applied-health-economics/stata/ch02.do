* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 2
* (original/AHE_2ed_Ch_2.do): the dynamics of self-assessed health in the BHPS.
clear all
do ahe_setup.do
parity_open ch02

use "$dd/AHE_2ed_Ch_2.dta", clear
xtset pid wavenum
sort pid wavenum
global xvars "widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 age4 yr9293 yr9394 yr9495 yr9596 yr9697 yr9798"
global xvarsm "widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 age4 yr9293 yr9394 yr9495 yr9596 yr9697 yr9798 lninc mlninc mwid mnvrmar mdivsep mhhsize mnch04 mnch511 mnch1218"

* the ordered probit that defines the estimation samples
oprobit hlstat $xvarsm, cluster(pid)
pex sec2_1_oprobit
pnum sec2_1_oprobit_cuts cut1 _b[/cut1] cut2 _b[/cut2] cut3 _b[/cut3] cut4 _b[/cut4] cut1_se _se[/cut1] cut4_se _se[/cut4]
gen insampm = 0
recode insampm 0 = 1 if e(sample)
sort pid wavenum
gen constant = 1
by pid: egen Ti = sum(constant) if insampm == 1
drop constant
sort pid wavenum
by pid: gen nextwavem = insampm[_n+1]
gen allwavesm = .
recode allwavesm . = 0 if Ti ~= 8
recode allwavesm . = 1 if Ti == 8
psumm sec2_1_samples Ti nextwavem allwavesm

* Table II of Contoyannis, Jones and Rice (2004): transitions of SAH, men and women
sort pid wavenum
by pid: gen hstatlag = hlstat[_n-1] if wavenum == wavenum[_n-1] + 1
forvalues m = 1(-1)0 {
    forvalues a = 1/5 {
        quietly count if male == `m' & hstatlag == `a' & hlstat < .
        local n = r(N)
        forvalues b = 1/5 {
            quietly count if male == `m' & hstatlag == `a' & hlstat == `b'
            pnum sec2_3_trans_m`m' p`a'`b' 100*r(N)/`n'
        }
    }
}

* Table III: means of the regressors in all data and in the two estimation samples
psumm sec2_3_all $xvars
psumm sec2_3_unbal $xvars if insampm == 1
psumm sec2_3_bal $xvars if allwavesm == 1

* Table IV: men who report the same health in all eight waves, or a single transition
gen count1 = 10^(wavenum-1)
gen hexgood = sahex==1 | sahgood==1
gen hpovpo = sahpoor==1 | sahvpoor==1
gen use = hexgood*count1
egen tot = sum(use), by(pid)
psumm sec2_3_always_good $xvars if tot == 11111111 & male == 1
gen single = inlist(tot, 1, 11, 111, 1111, 11111, 111111, 1111111)
psumm sec2_3_single_good $xvars if single & male == 1
drop use tot single
gen use = hpovpo*count1
egen tot = sum(use), by(pid)
psumm sec2_3_always_poor $xvars if tot == 11111111 & male == 1
gen single = inlist(tot, 1, 11, 111, 1111, 11111, 111111, 1111111)
psumm sec2_3_single_poor $xvars if single & male == 1

parity_close
