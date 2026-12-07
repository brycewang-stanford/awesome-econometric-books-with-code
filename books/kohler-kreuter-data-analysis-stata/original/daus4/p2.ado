*! Minimum Example Ado for Kohler/Kreuter-3e kkstata@web.de
program p2
version 12
	local p2 = e(chi2)/(e(chi2) + e(N))
	display "{txt}Aldrich & Nelson P^2 = {res}" %4.3f `p2'
end
