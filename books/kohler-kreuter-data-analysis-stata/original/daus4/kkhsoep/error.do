
foreach x in `c(alpha)' {
	local list `list' b`x'
	if "`x'"=="`k'" exit
}

local i 1984
foreach x in `c(alpha)' `list' {
	use `x'hbrutto
	isid hid_`i++'
}

