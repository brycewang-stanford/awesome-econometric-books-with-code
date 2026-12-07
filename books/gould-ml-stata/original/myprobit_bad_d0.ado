program myprobit_bad_d0
	version 18
	args todo b lnf
	tempvar xb lnfj
	mleval `xb' = `b'
	quietly {
		generate double `lnfj' = ln(  normal(`xb'))  if $ML_y1 == 1
		replace `lnfj' = ln(1-normal(`xb'))  if $ML_y1 == 0
		replace `lnfj' = sum(`lnfj')
		scalar `lnf' = `lnfj'[_N]
	}
end
