* PROGRAM FOR HOPIT, joint estimation of vignette component and own health model with cutpts determined by vignette component*
* 1. CUTPTS FUNCTIONS OF INDIVIDUAL CHARACTERISTICS, HEALTH INDEX FUNCTION OF VIGNETTE DUMMIES *
* 2. CUTPTS DEFINED BY VIGNETTE COMPONENT, HEALTH INDEX FUNCTION OF INDIVIDUAL CHARACTERISTICS *

#delimit ;
cap program drop hopit;
program define hopit;
args lnf b s 
		b_2 b_3 
		m1 m2 m3 m4 ; 

	tempvar b_1  p1_1 p2_1 p3_1 p4_1 p5_1
				 p1_2 p2_2 p3_2 p4_2 p5_2
				 p1_3 p2_3 p3_3 p4_3 p5_3
			      
				 p1 p2 p3 p4 p5; 
quietly {;

    gen double `p1_1' = 0; gen double `p2_1' = 0;	gen double `p3_1' = 0; gen double `p4_1' = 0; gen double `p5_1' = 0;
	gen double `p1_2' = 0; gen double `p2_2' = 0; gen double `p3_2' = 0; gen double `p4_2' = 0; gen double `p5_2' = 0; 
	gen double `p1_3' = 0; gen double `p2_3' = 0;	gen double `p3_3' = 0; gen double `p4_3' = 0; gen double `p5_3' = 0;
	

	gen double `p1' = 0; 	gen double `p2' = 0; gen double `p3' = 0; gen double `p4' = 0; gen double `p5' = 0; 

	gen double `b_1' = 0;

	replace `p1_1' = normal(`m1'-`b_1');
	replace `p2_1' = normal(`m2'-`b_1') - normal(`m1'-`b_1');
	replace `p3_1' = normal(`m3'-`b_1') - normal(`m2'-`b_1');
	replace `p4_1' = normal(`m4'-`b_1') - normal(`m3'-`b_1');
	replace `p5_1' = 1                      - normal(`m4'-`b_1');

	replace `p1_2' = normal(`m1'-`b_2');
	replace `p2_2' = normal(`m2'-`b_2') - normal(`m1'-`b_2');
	replace `p3_2' = normal(`m3'-`b_2') - normal(`m2'-`b_2');
	replace `p4_2' = normal(`m4'-`b_2') - normal(`m3'-`b_2');
	replace `p5_2' = 1                      - normal(`m4'-`b_2');

	replace `p1_3' = normal(`m1'-`b_3');
	replace `p2_3' = normal(`m2'-`b_3') - normal(`m1'-`b_3');
	replace `p3_3' = normal(`m3'-`b_3') - normal(`m2'-`b_3');
	replace `p4_3' = normal(`m4'-`b_3') - normal(`m3'-`b_3');
	replace `p5_3' = 1                      - normal(`m4'-`b_3');


	replace `p1' = normal((`m1'-`b')/`s') ;
	replace `p2' = normal((`m2'-`b')/`s') - normal((`m1'-`b')/`s');
	replace `p3' = normal((`m3'-`b')/`s') - normal((`m2'-`b')/`s');
	replace `p4' = normal((`m4'-`b')/`s')  - normal((`m3'-`b')/`s');
	replace `p5' = 1                          - normal((`m4'-`b')/`s');

	replace `lnf' =  ((vig1==1)*ln(`p1_1')+ (vig1==2)*ln(`p2_1')+ (vig1==3)*ln(`p3_1')+(vig1==4)*ln(`p4_1')+ (vig1==5)*ln(`p5_1'))
				+ ((vig2==1)*ln(`p1_2')+ (vig2==2)*ln(`p2_2')+ (vig2==3)*ln(`p3_2')+(vig2==4)*ln(`p4_2')+ (vig2==5)*ln(`p5_2'))
				+ ((vig3==1)*ln(`p1_3')+ (vig3==2)*ln(`p2_3')+ (vig3==3)*ln(`p3_3')+(vig3==4)*ln(`p4_3')+ (vig3==5)*ln(`p5_3'))

				+ ((y==1)*ln(`p1')+ (y==2)*ln(`p2')+ (y==3)*ln(`p3')+(y==4)*ln(`p4')+ (y==5)*ln(`p5')); 
	
	};
end;
#delimit cr
