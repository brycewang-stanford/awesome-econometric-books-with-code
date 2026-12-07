/*AVERAGE PARTIAL EFFECTS AFTER THE MULTIVARIATE PROBIT MODEL*/
preserve
	quietly{
		replace sc12=0
		replace sc45=0		
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 
		replace sc12=1
		replace sc45=0		
		mvppred xb_sc12
		drop xb_sc122 xb_sc123 xb_sc124 
		replace sc12=0
		replace sc45=1	
		mvppred xb_sc45
		drop xb_sc452 xb_sc453 xb_sc454 
		
		gen	PE_sc12=normal(xb_sc121)-normal(xb_ref1)	
		gen PE_sc45=normal(xb_sc451)-normal(xb_ref1)	
	}
	sum PE_sc12 PE_sc45
restore	

preserve
	quietly{
		replace lhqdg=0
		replace lhqhndA=0	
		replace lhqnone=0
		replace lhqoth=0
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 

		replace lhqdg=1
		replace lhqhndA=0	
		replace lhqnone=0
		replace lhqoth=0	
		mvppred xb_lhqdg
		drop xb_lhqdg2 xb_lhqdg3 xb_lhqdg4 
		
		replace lhqdg=0
		replace lhqhndA=1	
		replace lhqnone=0
		replace lhqoth=0		
		mvppred xb_lhqhndA
		drop xb_lhqhndA2 xb_lhqhndA3 xb_lhqhndA4 
		
		replace lhqdg=0
		replace lhqhndA=0
		replace lhqnone=1
		replace lhqoth=0		
		mvppred xb_lhqnone
		drop xb_lhqnone2 xb_lhqnone3 xb_lhqnone4  
		
		replace lhqdg=0
		replace lhqhndA=0
		replace lhqnone=0
		replace lhqoth=1		
		mvppred xb_lhqoth
		drop xb_lhqoth2 xb_lhqoth3 xb_lhqoth4 
		
		gen	PE_lhqdg=normal(xb_lhqdg1)-normal(xb_ref1)	
		gen PE_lhqhndA=normal(xb_lhqhndA1)-normal(xb_ref1)	
		gen PE_lhqnone=normal(xb_lhqnone1)-normal(xb_ref1)	
		gen PE_lhqoth=normal(xb_lhqoth1)-normal(xb_ref1)	

	}
	sum PE_lhqdg PE_lhqhndA PE_lhqnone PE_lhqoth
restore	

preserve
	quietly{
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=0
		replace wkshft1=0
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 

		replace part=1
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=0
		replace wkshft1=0
		mvppred xb_part
		drop xb_part2 xb_part3 xb_part4 
		
		replace part=0
		replace unemp=1	
		replace sick=0
		replace retd=0
		replace keephse=0	
		replace wkshft1=0
		mvppred xb_unemp
		drop xb_unemp2 xb_unemp3 xb_unemp4 
		
		replace part=0
		replace unemp=0	
		replace sick=1
		replace retd=0
		replace keephse=0		
		replace wkshft1=0
		mvppred xb_sick
		drop xb_sick2 xb_sick3 xb_sick4 
		
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=1
		replace keephse=0		
		replace wkshft1=0
		mvppred xb_retd
		drop xb_retd2 xb_retd3 xb_retd4 
		
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=1
		replace wkshft1=0
		mvppred xb_keephse
		drop xb_keephse2 xb_keephse3 xb_keephse4 
		
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=0
		replace wkshft1=1
		mvppred xb_wkshft
		drop xb_wkshft2 xb_wkshft3 xb_wkshft4 

		gen	PE_part=normal(xb_part1)-normal(xb_ref1)	
		gen PE_unemp=normal(xb_unemp1)-normal(xb_ref1)	
		gen PE_sick=normal(xb_sick1)-normal(xb_ref1)	
		gen PE_retd=normal(xb_retd1)-normal(xb_ref1)	
		gen PE_keephse=normal(xb_keephse1)-normal(xb_ref1)	
		gen PE_wkshft1=normal(xb_wkshft1)-normal(xb_ref1)	
	}
	sum PE_part PE_unemp PE_sick PE_retd PE_keephse PE_wkshft1
restore	

foreach x in sah nsmoker alqprud ethwheur male{ 
preserve
	quietly{
		replace `x'=0
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 
		replace `x'=1		
		mvppred xb_`x'
		drop xb_`x'2
		gen	PE_`x'=normal(xb_`x'1)-normal(xb_ref1)	
	}
	sum PE_`x'
restore
}

preserve
	quietly{
		replace rural=0
		replace suburb=0		
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 
		replace rural=1
		replace suburb=0	
		mvppred xb_rural
		drop xb_rural2 xb_rural3 xb_rural4 
		replace rural=0
		replace suburb=1	
		mvppred xb_suburb
		drop xb_suburb2 xb_suburb3 xb_suburb4 
		
		gen	PE_rural=normal(xb_rural1)-normal(xb_ref1)	
		gen PE_suburb=normal(xb_suburb1)-normal(xb_ref1)	
	}
	sum PE_rural PE_suburb
restore	

preserve
	quietly{
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 
		replace height=height+1	
		mvppred xb_height
		drop xb_height2 xb_height3 xb_height4 
		gen	PE_height=normal(xb_height1)-normal(xb_ref1)	
	}
	sum PE_height
restore

preserve
	quietly{
		mvppred xb_ref
		drop xb_ref2 xb_ref3 xb_ref4 
		replace age=age+1	
		replace age2=(age^2)/100
		mvppred xb_age
		drop xb_age2 xb_age3 xb_age4 
		gen	PE_age=normal(xb_age1)-normal(xb_ref1)	
	}
	sum PE_age
restore
