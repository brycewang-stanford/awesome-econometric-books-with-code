
/* Program for GOP  - cutpoints are functions of individual characteristics, health index function of vignette dummies */
cap program drop gop
program define gop

args lnf b m1 m2 m3 m4 

	tempvar p1 p2 p3 p4 p5 
quietly {
    gen double `p1' = 0
	gen double `p2' = 0
	gen double `p3' = 0
	gen double `p4' = 0
	gen double `p5' = 0

	replace `p1' = normal(`m1'-`b')
	replace `p2' = normal(`m2'-`b') - normal(`m1'-`b')
	replace `p3' = normal(`m3'-`b') - normal(`m2'-`b')
	replace `p4' = normal(`m4'-`b') - normal(`m3'-`b')
	replace `p5' = 1                   - normal(`m4'-`b')

	replace `lnf' = (vig==1)*ln(`p1')+ (vig==2)*ln(`p2')+ (vig==3)*ln(`p3')+(vig==4)*ln(`p4')+ (vig==5)*ln(`p5')  
}
end


