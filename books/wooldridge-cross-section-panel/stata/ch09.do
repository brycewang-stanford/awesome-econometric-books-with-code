* Chapter 9: simultaneous equations models (labor supply and wage offer).
clear all
do wcs_setup.do
parity_open ch09

* Example 9.5  Identification and 2SLS
use "$wcs/mroz", clear
reg hours lwage educ age kidslt6 kidsge6 nwifeinc
pex ex9_5_ols
ivreg2 hours educ age kidslt6 kidsge6 nwifeinc (lwage = exper expersq)
endoglast
pex ex9_5_supply
qui ivreg2 hours educ age kidslt6 kidsge6 nwifeinc (lwage = exper expersq)
psc ex9_5_supply_sargan e(sargan)
reg hours educ age kidslt6 kidsge6 nwifeinc exper expersq if lwage < .
pex ex9_5_rf_hours
test age kidslt6 kidsge6 nwifeinc
psc ex9_5_rf_hoursF r(F)
ivreg2 lwage educ exper expersq (hours = educ age kidslt6 kidsge6 nwifeinc)
endoglast
pex ex9_5_wage
qui ivreg2 lwage educ exper expersq (hours = educ age kidslt6 kidsge6 nwifeinc)
psc ex9_5_wage_sargan e(sargan)
reg lwage educ age kidslt6 kidsge6 nwifeinc exper expersq
pex ex9_5_rf_wage
test age kidslt6 kidsge6 nwifeinc
psc ex9_5_rf_wageF r(F)

* Example 9.6  A nonlinear simultaneous equations model
gen double lwagesq = lwage^2
gen double agesq = age^2
gen double educsq = educ^2
gen double nwifeincsq = nwifeinc^2
ivreg2 hours educ age kidslt6 kidsge6 nwifeinc (lwage lwagesq = exper expersq agesq educsq nwifeincsq)
endoglast
pex ex9_6
qui ivreg2 hours educ age kidslt6 kidsge6 nwifeinc (lwage lwagesq = exper expersq agesq educsq nwifeincsq)
psc ex9_6_sargan e(sargan)

parity_close
