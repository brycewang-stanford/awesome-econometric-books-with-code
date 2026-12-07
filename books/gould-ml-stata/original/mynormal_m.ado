program mynormal_m
	version 18
	syntax varlist [if] [in] [, vce(passthru) ]
	gettoken y rhs : varlist
	ml model lf mynormal_lf_m() (`y' = `rhs') () `if' `in', `vce'
	ml maximize
end
