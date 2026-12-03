capture program drop showcoding
program define showcoding
  version 11.1
  syntax varlist [if] 

  tokenize `varlist'
  local v1 `1'

  preserve

  quietly drop if missing(`v1')

  contract `varlist' `if' , freq(_Freq_)
  sort `v1'
  list `varlist', abb(30) sep(0) noobs nolabel
 
  restore

end

