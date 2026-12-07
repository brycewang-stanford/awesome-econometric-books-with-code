// Example files of GSOEP database
// -------------------------------
// kkstata@web.de

version 19.5
capture which soepuse
if _rc ssc install soepuse
clear
set more off 

local gsoep ~/boxup/LMES/Data/SOEP/soep38/soepdata/raw

capture mkdir kkhsoep

// Retrive data
// ------------

soepuse  ///
  d1110484 d1110485 d1110486 d1110487 d1110488 d1110489  ///
  d1110490 d1110491 d1110492 d1110493 d1110494 d1110495  ///
  d1110496 d1110497 d1110498 d1110499  ///
  d1110400 d1110401 d1110402 d1110403 d1110404 d1110405  ///
  d1110406 d1110407 d1110408 d1110409  ///
  d1110410 d1110411 d1110412 d1110413 d1110414 d1110415  ///
  d1110416 d1110417 d1110418 d1110419 d1110420 ///
  ///
  d1110684 d1110685 d1110686 d1110687 d1110688 d1110689  ///
  d1110690 d1110691 d1110692 d1110693 d1110694 d1110695  ///
  d1110696 d1110697 d1110698 d1110699  ///
  d1110600 d1110601 d1110602 d1110603 d1110604 d1110605  ///
  d1110606 d1110607 d1110608 d1110609  ///
  d1110610 d1110611 d1110612 d1110613 d1110614 d1110615  ///
  d1110616 d1110617 d1110618 d1110619 d1110620 ///
  ///
  d1110784 d1110785 d1110786 d1110787 d1110788 d1110789  ///
  d1110790 d1110791 d1110792 d1110793 d1110794 d1110795  ///
  d1110796 d1110797 d1110798 d1110799  ///
  d1110700 d1110701 d1110702 d1110703 d1110704 d1110705  ///
  d1110706 d1110707 d1110708 d1110709  ///
  d1110710 d1110711 d1110712 d1110713 d1110714 d1110715  ///
  d1110716 d1110717 d1110718 d1110719 d1110720 ///
  ///
  d1110984 d1110985 d1110986 d1110987 d1110988 d1110989  ///
  d1110990 d1110991 d1110992 d1110993 d1110994 d1110995  ///
  d1110996 d1110997 d1110998 d1110999  ///
  d1110900 d1110901 d1110902 d1110903 d1110904 d1110905  ///
  d1110906 d1110907 d1110908 d1110909  ///
  d1110910 d1110911 d1110912 d1110913 d1110914 d1110915  ///
  d1110916 d1110917 d1110918 d1110919 d1110920 ///
  ///
  e1110184 e1110185 e1110186 e1110187 e1110188 e1110189  ///
  e1110190 e1110191 e1110192 e1110193 e1110194 e1110195  ///
  e1110196 e1110197 e1110198 e1110199  ///
  e1110100 e1110101 e1110102 e1110103 e1110104 e1110105  ///
  e1110106 e1110107 e1110108 e1110109  ///
  e1110110 e1110111 e1110112 e1110113 e1110114 e1110115  ///
  e1110116 e1110117 e1110118 e1110119 e1110120 ///
  ///
  e1110384 e1110385 e1110386 e1110387 e1110388 e1110389  ///
  e1110390 e1110391 e1110392 e1110393 e1110394 e1110395  ///
  e1110396 e1110397 e1110398 e1110399  ///
  e1110300 e1110301 e1110302 e1110303 e1110304 e1110305  ///
  e1110306 e1110307 e1110308 e1110309  ///
  e1110310 e1110311 e1110312 e1110313 e1110314 e1110315  ///
  e1110316 e1110317 e1110318 e1110319 e1110320 ///
  ///
  i1110184 i1110185 i1110186 i1110187 i1110188 i1110189  ///
  i1110190 i1110191 i1110192 i1110193 i1110194 i1110195  ///
  i1110196 i1110197 i1110198 i1110199  ///
  i1110100 i1110101 i1110102 i1110103 i1110104 i1110105  ///
  i1110106 i1110107 i1110108 i1110109  ///
  i1110110 i1110111 i1110112 i1110113 i1110114 i1110115  ///
  i1110116 i1110117 i1110118 i1110119 i1110120 ///
  ///
  i1110284 i1110285 i1110286 i1110287 i1110288 i1110289  ///
  i1110290 i1110291 i1110292 i1110293 i1110294 i1110295  ///
  i1110296 i1110297 i1110298 i1110299  ///
  i1110200 i1110201 i1110202 i1110203 i1110204 i1110205  ///
  i1110206 i1110207 i1110208 i1110209  ///
  i1110210 i1110211 i1110212 i1110213 i1110214 i1110215  ///
  i1110216 i1110217 i1110218 i1110219 i1110220 ///
  ///
  i1111084 i1111085 i1111086 i1111087 i1111088 i1111089  ///
  i1111090 i1111091 i1111092 i1111093 i1111094 i1111095  ///
  i1111096 i1111097 i1111098 i1111099  ///
  i1111000 i1111001 i1111002 i1111003 i1111004 i1111005  ///
  i1111006 i1111007 i1111008 i1111009  ///
  i1111110 i1111111 i1111112 i1111113 i1111114 i1111115  ///
  i1111116 i1111117 i1111118 i1111119 i1111120 ///
  using `gsoep' ///
  , ftyp(pequiv) waves(1984/2020) design(any) 

soepadd  ///
  abula bbula cbula dbula ebula fbula gbula hbula ibula jbula kbula ///
  lbula mbula nbula obula pbula qbula rbula sbula tbula ubula vbula ///
  wbula xbula ybula zbula ///
  babula bbbula bcbula bdbula bebula bfbula bgbula bhbula bibula ///
  bjbula bkbula ///
  , waves(1984/2020) ftyp(hbrutto)

soepadd  ///
  ap5601 bp7901 cp7901 dp8801 ep7701 fp9301 gp8501 ///
  hp9001 ip9001 jp9001 kp9201 lp9801 mp8401 np9401 ///
  op9701 pp111 qp116 rp111 sp111 tp118 up123 ///
  vp129 wp119 xp128 yp130 zp123 ///
  bap128 bbp129 bcp125 bdp131 bep119 bfp144 bgp144 bhp_183 ///
  bip_172 bjp_168 bkp_170 ///
  ap5602 bp7902 cp7902 dp8802 ep7702 fp9302 gp8502 ///
  hp9002 ip9002 jp9002 kp9202 lp9802 mp8402 np9402 ///
  op9702 pp11201 qp11701 rp112 sp11201 tp11901 up12401 vp13001 ///
  wp12001 xp12901 yp13101 zp12401 ///
  bap12901  bbp13001  bcp12601  bdp13201  bep12001  bfp14501  ///
  bgp14501  bhp_184_01  bip_173_01  bjp_169_01  bkp_171_01 ///
  ap5603 bp7903 cp7903 dp8803 ep7703 fp9303 gp8503 ///
  hp9003 ip9003 jp9003 kp9203 lp9803 mp8403 np9403 ///
  op9703 pp11202 qp11702 rp113 sp11202 tp11902 up12402 vp13002 ///
  wp12002 xp12902 yp13102 zp12402 ///
  bap12902 bbp13002 bcp12602 bdp13202 bep12002 bfp14502 bgp146 ///
  bhp_185 bip_174 bjp_170 bkp_172 ///
  ap6801 bp9301 cp9601 dp9801 ep89 fp108 gp109 ///
  hp10901 ip10901 jp10901 kp10401 lp10401 mp11001 np11701 ///
  op12301 pp13501 qp14301 rp13501 sp13501 tp14201 up14501 vp154 ///
  wp142 xp149 yp15501 zp15701  ///
  bap160 bbp15201 bcp151 bdp15801 bep151 bfp174 bgp175 bhp_205 ///
  bip_202_01 bjp_210 bkp_204  ///
  , waves(1984/2020) ftyp(p)

merge m:1 cid using `gsoep'/../design ///
  , keepusing(rgroup hsample) keep(3) nogen


// Subsample of dataset
// --------------------

local full = _N
keep if inrange(rgroup,1,4)   // Random Groups 1-4, (no overlap with data1!)
keep if inrange(hsample,1,6) | inlist(hsample,10,11) // We use standard samples only

drop rgroup hsample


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
gen long helper = .
generate hid_1984_n = cid_n
forv i = 1985(1)2020  {

	summarize hid_`=`i'-1'_n, meanonly
	local maxid = r(max)

	replace helper = `maxid'  + _n * 10 + int(rnormal(0,10))  

	generate long hid_`i'_n = hid_`=`i'-1'_n if hid_`i'== hid_`=`i'-1'
	bys hid_`i': replace hid_`i'_n = helper[1] if hid_`i' != hid_`=`i'-1'
	replace hid_`i'_n = hid_`i' if hid_`i' < 0 
}

// Anonymize Income
// -----------------

unab hhpost: i11101*
unab hhpre: i11102*
unab earnings: i11110*
unab hid: hid*
sort pid
foreach list in hhpost hhpre earnings {
	tokenize `hid'
	foreach var of local `list'  {
		replace `var' =  ///
		  cond(`var' <= 100,  ///
		  round(`var' + rnormal(0,`var'/10)) , ///
		  round(`var' + rnormal(0,100))) ///
		  if `var' > 0 & `var' < .
		
		_pctile `var' if `var'>0, percentiles(99)
		local y = r(r1)
		_pctile `var' if `var'>= `y', percentiles(50)
		replace `var' = round(r(r1) + rnormal(0,100)) if `var' >=`y'
		note `var': Top 1% is random value around Median of top 1 percent
		replace `var' = . if `var'<0
		by `1' (pid), sort: replace `var' = `var'[1]
		macro shift
	}
}

// Merge some states
// --------------------------

foreach var of varlist *bula {
	replace `var' = 11 if `var'==0
	replace `var' = 7 if `var'==10
	replace `var' = 2 if `var'==4

	label define `var' 7 `"`:label (`var') 7' & Saarland"', modify
	label define `var' 2 `"`:label (`var') 2' & Bremen"', modify
	
}

// Saving
// ------

// Prepare for Saving
replace pid=pid_n
replace cid=cid_n

forv i = 1984/2020 {
	replace hid_`i' = hid_`i'_n
}
drop *_n

label data "SOEP-core v38.1 (Kohler/Kreuter/Haensch)"
compress


// ppfad
preserve
keep cid pid hid_* *netto
save kkhsoep/ppfad, replace

// P-files
restore, preserve
local stubs `c(alpha)'
foreach stub in `c(alpha)' {
	local stubs `stubs' b`stub'
	if "`stub'" == "k" exit
}

local i 1984
foreach stub of local stubs {
	keep if inrange(`stub'netto,10,19)
	keep cid pid hid_`i++' `stub'p*
	save kkhsoep/`stub'p, replace
	restore, preserve
}

// Equiv-files
tokenize `stubs'
forv i = 1984/2020 {
	keep if inrange(`1'netto,10,19)
	local y = substr("`i'",3,2)
	keep cid pid hid_`i' d111*`y' i111*`y' e111*`y' 
	save kkhsoep/`1'pequiv, replace
	macro shift
	restore, preserve
}

// Hbrutto
tokenize `stubs'
forv i = 1984/2020 {
	by hid_`i', sort: generate x = inrange(`1'netto,10,19)
	by hid_`i' (x), sort: keep if _n==_N & x 
	keep cid hid_`i' `1'bula 
	save kkhsoep/`1'hbrutto, replace
	macro shift
	restore, preserve
}


exit
