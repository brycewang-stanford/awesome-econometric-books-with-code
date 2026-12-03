program define qroots
quietly {
	syntax , A(real) B(real) C(real)
	local disc = (`b')^2 - (4 * (`a') * (`c'))
	if (`disc'==0) {
		local r1 = -(`b')/2*(`a')
		local r2 = `r1'
		local m1 = sqrt(`r1')
		local m2 = `m1'
	}
	if (`disc'>0) {
		local r1 = (-(`b') + sqrt(`disc'))/(2*(`a'))
		local r2 = (-(`b') - sqrt(`disc'))/(2*(`a'))
		local m1 = sqrt(`r1')
		local m2 = sqrt(`r2')
	}
	if (`disc'<0) {
		local temp = sqrt(abs(`disc'))/(2*(`a'))
		local mb = -(`b')/(2*(`a'))
		local r1 = "`mb' + `temp'*i"
		local r2 = "`mb' - `temp'*i"
		local m1 = sqrt((`mb')*(`mb') + (`temp')*(`temp'))
		local m2 = `m1'
	}
	local mb = -(`b')
	local ac = abs(`c')
	local sign "+"
	if ((`c')>0) {
		local sign "-"
	}
	if (`disc' >0) {
		noi di in ye _n "y(t) = `mb'*y(t-1) `sign' `ac'*y(t-2)" _n _col(5) "Discriminant " %6.2f = `disc' _n _col(5) "Roots  r1 = " %6.2f `r1' ",  r2 = " %6.2f `r2' _n _col(5) "Moduli  |r1| = " %6.2f `m1' ", |r2| = " %6.2f `m2'
	}
	else if (`disc' ==0) {
		noi di in ye _n "y(t) = `mb'*y(t-1) `sign' `ac'*y(t-2)" _n _col(5) "Discriminant " %6.2f = `disc' _n _col(5) "Roots  r1 = r2 = " %6.2f `r1' _n _col(5) "Modulus  |r1| = " %6.2f
	}
	else {
		noi di in ye _n "y(t) = `mb'*y(t-1) `sign' `ac'*y(t-2)" _n _col(5) "Discriminant " %6.2f = `disc' _n _col(5) "Roots  r1 = " %6.2f `mb' " + " %6.2f `temp' "*i,  r2 = " %6.2f  `mb' " - " %6.2f `temp' "*i" _n _col(5) "Modulus  |r1| = " %6.2f `m1'
	}
}
end

