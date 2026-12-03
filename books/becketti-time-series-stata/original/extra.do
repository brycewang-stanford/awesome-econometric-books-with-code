clear
set more off
capture log close
log using extra, replace
/*
	DON'T RERUN--leave as is
*/
use ${ITSUS_DATA}/monthlyrates, clear
keep date year month pmms30
tempfile rates
sort date
save `rates'
use mbs, clear
sort date
merge date using `rates'
label define month 1 Jan 2 Feb 3 Mar 4 Apr 5 May 6 Jun 7 Jul 8 Aug 9 Sep 10 Oct 11 Nov 12 Dec
label values month month
graph bar cpr if pmms30-wac>0.5 & age>36 & year>1993 & year<2008, over(month) ytitle(Percent)
graph export FI_discseas.eps, replace  /* Don't accidentally overwrite */
log close
