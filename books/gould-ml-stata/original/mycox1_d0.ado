program mycox1_d0
	version 18
	args todo b lnf
	local t "$ML_y1"		// $ML_y1 is t
	local d "$ML_y2"		// $ML_y2 is d
	tempvar xb B A sumd negt last L
	mleval `xb' = `b'
	quietly generate double `negt' = -`t'
	local by "`negt' `d'"
	local byby "by `by'"
	sort `by'
	quietly {
		generate double `B' = sum(exp(`xb'))
		`byby': generate double `A' = cond(_n==_N, sum(`xb'), .) if `d'==1
		`byby': generate `sumd' = cond(_n==_N, sum(`d'), .)
		`byby': generate byte `last' = (_n==_N & `d' == 1)
		generate double `L' = `A' - `sumd'*ln(`B') if `last'
		mlsum `lnf' = `L' if `last'
	}
end
