program myprobit_d0
	version 18
	args todo b lnf
	tempvar xb lj
	mleval `xb' = `b'
	quietly {
		generate double `lj'  = normal( `xb')  if $ML_y1 == 1
		replace `lj'  = normal(-`xb')  if $ML_y1 == 0
		mlsum `lnf' = ln(`lj')
	}
end
