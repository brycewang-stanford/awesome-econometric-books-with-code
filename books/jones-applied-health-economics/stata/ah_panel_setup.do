* Sample and variables of Chapters 9 and 10 (the opening blocks of the book's
* AHE_2ed_Ch_9.do and AHE_2ed_Ch_10.do). Argument: the variable order of
* $xvars (9 = Chapter 9, lninc after nonwhite; 10 = Chapter 10, lninc last).
args chapter
use "$dd/AHE_2ed_Ch_2.dta", clear
xtset pid wavenum
sort pid wavenum
clonevar hprob = hllt
recode hprob -9=.
recode hprob -1=.
recode hprob 2=0
if `chapter' == 9 {
    global xvars "male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite lninc prof mantech skillmn ptskill unskill armed"
}
else {
    global xvars "male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite prof mantech skillmn ptskill unskill armed lninc"
}
global xvars_f "i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed"
quietly probit hprob $xvars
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
clonevar y = hprob
sort pid wavenum
foreach X of varlist male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite selfemp unemp retired matleave famcare student ltsick prof mantech skillmn ptskill unskill armed lninc hlghq1 hprob {
    by pid: gen `X't1 = `X'[1]
}
foreach X of varlist male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite selfemp unemp retired matleave famcare student ltsick prof mantech skillmn ptskill unskill armed lninc hlghq1 hprob sahex sahfair sahpoor sahvpoor {
    by pid: gen `X't_1 = `X'[_n-1]
}
global z1 "malet1 widowedt1 nvrmart1 divsept1 deghdegt1 hndalevt1 ocset1 hhsizet1 nch04t1 nch511t1 nch1218t1 aget1 age2t1 age3t1 nonwhitet1 selfempt1 unempt1 retiredt1 matleavet1 famcaret1 studentt1 ltsickt1 proft1 mantecht1 skillmnt1 ptskillt1 unskillt1 armedt1 lninct1 hlghq1t1 hprobt1 sexzero sfazero spozero svpzero"
global xvard "hprobt_1 male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite prof mantech skillmn ptskill unskill armed lninc"
global xvard_f "i.hprobt_1 i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed lninc"
global xvarw "hprobt_1 male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite lninc prof mantech skillmn ptskill unskill armed hprobt1 mlninc"
global xvarw_f "i.hprobt_1 i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed i.hprobt1 mlninc"
sort pid wavenum
