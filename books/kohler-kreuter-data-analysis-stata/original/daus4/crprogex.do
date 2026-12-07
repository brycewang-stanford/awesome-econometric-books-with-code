// Example file for programming chapter
// -----------------------------------
// kkstata@web.de

// Intro
// -----

version 19.5
capture which soepuse
if _rc ssc install soepuse
clear

local gsoep ~/boxup/LMES/Data/SOEP/soep38/soepdata/raw


// Retrive data
// ------------

soepuse ///
  ap6801 bp9301 cp9601 dp9801 ep89 fp108 gp109 ///
  hp10901 ip10901 jp10901 kp10401 lp10401 mp11001 np11701 ///
  op12301 pp13501 qp14301 rp13501 sp13501 tp14201 up14501 vp154 ///
  wp142 xp149 yp15501 zp15701  ///
  bap160 bbp15201 bcp151 bdp15801 bep151 bfp174 bgp175 bhp_205 ///
  bip_202_01 bjp_210 bkp_204  ///
  using `gsoep' ///
  , ftyp(p) waves(1984/2020) keep(gebjahr)

// Subsample of dataset
// --------------------

merge m:1 cid using `gsoep'/../design ///
  , keepusing(rgroup) keep(3) nogen

keep if inrange(rgroup,1,4)   // 3 Random Groups 1-4, no overlap with data1
drop rgroup 

// Anonymize Identifiers
// ---------------------

set seed 29071970
generate double r = runiform()

// HHNR
bysort cid (r): generate tag = 1 - (_n==1)
sort tag r
generate cid_n = int(_n * 50) + int(rnormal(0,10)) if !tag
bysort cid_n (r): assert _N==1 if !tag
by cid (cid_n r), sort: replace cid_n = cid_n[1]

// Persnr
bysort cid_n (r): generate long pid_n = (cid_n*100)+_n

// hhnrakt
drop hid_*

// Set varnames, value labels and variable labels
// ----------------------------------------------

label variable pid "Never changing person ID"
label variable cid "Original household number"

ren gebjahr ybirth
label variable ybirth "Year of birth" 


// Saving
// ------

// Prepare for Saving
replace pid=pid_n
replace cid=cid_n

keep cid pid ybirth ap6801-bkp_204

compress
save progex, replace

exit
