clear
set more off
capture log close
log using var-9, replace
/*
	Structural VAR
*/
capture constraint drop _all
capture erase lr.irf
/*
	Long-run SVAR
*/
use ${ITSUS_DATA}/varexample, clear
matrix C = [.,.\0,.]
matrix list C
svar fedfunds unrate if date<=tq(2002q1), lags(1 2 3 4) lreq(C) nolog
matrix C = [.,0,0\0,.,0\.,0,.]
matrix list C
svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) lreq(C) nolog
matrix C = [.,0,.\0,.,0\.,0,.]
matrix list C
//svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) lreq(C) nolog
/*
	The svar command above should fail identification
*/
log close
