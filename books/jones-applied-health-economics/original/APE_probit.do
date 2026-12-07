/*AVERAGE PARTIAL EFFECTS AFTER THE PROBIT MODEL*/
preserve
	quietly{
		replace sc12=0
		replace sc45=0		
		predict xb_ref,xb
		replace sc12=1
		replace sc45=0		
		predict xb_sc12,xb
		replace sc12=0
		replace sc45=1	
		predict xb_sc45,xb

		gen	PE_sc12=normal(xb_sc12)-normal(xb_ref)	
		gen PE_sc45=normal(xb_sc45)-normal(xb_ref)	
	}
	sum PE_sc12 PE_sc45
restore	

preserve
	quietly{
		replace lhqdg=0
		replace lhqhndA=0	
		replace lhqnone=0
		replace lhqoth=0
		predict xb_ref,xb
		replace lhqdg=1
		replace lhqhndA=0	
		replace lhqnone=0
		replace lhqoth=0	
		predict xb_lhqdg,xb
		replace lhqdg=0
		replace lhqhndA=1	
		replace lhqnone=0
		replace lhqoth=0		
		predict xb_lhqhndA,xb
		replace lhqdg=0
		replace lhqhndA=0
		replace lhqnone=1
		replace lhqoth=0		
		predict xb_lhqnone,xb
		replace lhqdg=0
		replace lhqhndA=0
		replace lhqnone=0
		replace lhqoth=1		
		predict xb_lhqoth,xb

		gen	PE_lhqdg=normal(xb_lhqdg)-normal(xb_ref)	
		gen PE_lhqhndA=normal(xb_lhqhndA)-normal(xb_ref)	
		gen PE_lhqnone=normal(xb_lhqnone)-normal(xb_ref)	
		gen PE_lhqoth=normal(xb_lhqoth)-normal(xb_ref)	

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
		predict xb_ref,xb
		replace part=1
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=0
		replace wkshft1=0
		predict xb_part,xb
		replace part=0
		replace unemp=1	
		replace sick=0
		replace retd=0
		replace keephse=0
		replace wkshft1=0
		predict xb_unemp,xb
		replace part=0
		replace unemp=0	
		replace sick=1
		replace retd=0
		replace keephse=0
		replace wkshft1=0
		predict xb_sick,xb
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=1
		replace keephse=0	
		replace wkshft1=0
		predict xb_retd,xb
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=1
		replace wkshft1=0
		predict xb_keephse,xb
		replace part=0
		replace unemp=0	
		replace sick=0
		replace retd=0
		replace keephse=0
		replace wkshft1=1
		predict xb_wkshft,xb

		
		gen	PE_part=normal(xb_part)-normal(xb_ref)	
		gen PE_unemp=normal(xb_unemp)-normal(xb_ref)	
		gen PE_sick=normal(xb_sick)-normal(xb_ref)	
		gen PE_retd=normal(xb_retd)-normal(xb_ref)	
		gen PE_keephse=normal(xb_keephse)-normal(xb_ref)	
		gen PE_wkshft1=normal(xb_wkshft)-normal(xb_ref)	
	}
	sum PE_part PE_unemp PE_sick PE_retd PE_keephse PE_wkshft1
restore	

foreach x in sah nsmoker alqprud ethwheur male{ 
preserve
	quietly{
		replace `x'=0
		predict xb_ref,xb
		replace `x'=1		
		predict xb_`x',xb

		gen	PE_`x'=normal(xb_`x')-normal(xb_ref)	
	}
	sum PE_`x'
restore
}


preserve
	quietly{
		replace rural=0
		replace suburb=0		
		predict xb_ref,xb
		replace rural=1
		replace suburb=0	
		predict xb_rural,xb
		replace rural=0
		replace suburb=1	
		predict xb_suburb,xb

		gen	PE_rural=normal(xb_rural)-normal(xb_ref)	
		gen PE_suburb=normal(xb_suburb)-normal(xb_ref)	
	}
	sum PE_rural PE_suburb
restore	

preserve
	quietly{
		predict xb_ref,xb
		replace height=height+1	
		predict xb_height,xb
		gen	PE_height=normal(xb_height)-normal(xb_ref)	
	}
	sum PE_height
restore

preserve
	quietly{
		predict xb_ref,xb
		replace age=age+1	
		replace age2=(age^2)/100
		predict xb_age,xb
		gen	PE_age=normal(xb_age)-normal(xb_ref)	
	}
	sum PE_age
restore
