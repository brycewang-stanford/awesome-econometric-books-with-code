
set more off
capture log close
log using juststata-5, replace
/*
	Making a date
*/
clear
input month day year
1 1 1492
1 2 1492
1 3 1492
end
generate date = mdy(month,day,year)
list
display mdy(1,1,1960)
display mdy(1,2,1960)
display mdy(12,31,1959)
tsset date, daily
list
describe date
format date %9.0g
list
display %tm 0
display %tmm_Y 0
display %tqCCYY:q 0
display %tdn/D/Y 0
display mdy(3,27,2009)
display date("3/27/2009","MDY")
display date("03/27/2009","MDY")
display date("2009-03-27","YMD")
display date("3/27/09","MD20Y")
display %td date("3/27/09","MD19Y")
drop month day year
format date %tdn/D/Y
list
generate day = day(date)
generate week = week(date)
generate month = month(date)
generate quarter = quarter(date)
generate half = halfyear(date)
generate year = year(date)
list
generate dow = dow(date)
generate doy = doy(date)
format date %tdDayname,_Month_dd,_CCYY
list date dow doy
label define dow 0 Sunday 1 Monday 2 Tuesday 3 Wednesday 4 Thursday 5 Friday 6 Saturday
label values dow dow
list dow
drop day-doy
format date %tdn/D/Y
generate month = mofd(date)
list
format month %tmm_Y
list



log close
exit

use ${ITSUS_DATA}/wbdata, clear

graph export JUSTSTATA_marker.eps, replace
