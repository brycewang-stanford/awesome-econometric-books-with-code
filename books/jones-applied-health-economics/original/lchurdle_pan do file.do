
* PROGRAM TO ESTIMATE  LC HURDLE (LOGIT+TRUNC NB2) FOR PANEL DATA (4 WAVES, BALANCED PANEL)
* WITH 2 LATENT CLASSES
#delimit ;
capture program drop lchurdle_pan;
program define lchurdle_pan;

	args		lnf	b1_pr_w1 b1_tr_w1 a1_tr_w1
					b2_pr_w1 b2_tr_w1 a2_tr_w1
					bpi
					b1_pr_w2			b1_pr_w3		b1_pr_w4
					b2_pr_w2			b2_pr_w3		b2_pr_w4
					b1_tr_w2 a1_tr_w2 	b1_tr_w3 a1_tr_w3	b1_tr_w4 a1_tr_w4   
					b2_tr_w2 a2_tr_w2 	b2_tr_w3 a2_tr_w3	b2_tr_w4 a2_tr_w4 ;

	tempvar		 f_1 f_2 pi;
	gen double `f_1'=0; gen double `f_2'=0; gen double `pi'=0;

	quietly replace `pi'   =	exp(`bpi')/(1+exp(`bpi'));
    	quietly replace `f_1' =       (lngamma(y1+1/`a1_tr_w1') -lngamma(1/`a1_tr_w1')  - lngamma(y1+1) - log((1+`a1_tr_w1'*exp(`b1_tr_w1'))^(1/`a1_tr_w1')-1) -y1*log(1+exp(-`b1_tr_w1')/`a1_tr_w1')) * (y1>0) 
							- log(exp(`b1_pr_w1') +1)   + `b1_pr_w1'*(y1>0)  
							+(lngamma(y2+1/`a1_tr_w2') -lngamma(1/`a1_tr_w2')	- lngamma(y2+1) - log((1+`a1_tr_w2'*exp(`b1_tr_w2'))^(1/`a1_tr_w2')-1) -y2*log(1+exp(-`b1_tr_w2')/`a1_tr_w2')) * (y2>0) 
							- log(exp(`b1_pr_w2') +1)   + `b1_pr_w2'*(y2>0)  
							+(lngamma(y3+1/`a1_tr_w3') -lngamma(1/`a1_tr_w3')	- lngamma(y3+1) - log((1+`a1_tr_w3'*exp(`b1_tr_w3'))^(1/`a1_tr_w3')-1) -y3*log(1+exp(-`b1_tr_w3')/`a1_tr_w3')) * (y3>0) 
							- log(exp(`b1_pr_w3') +1)   + `b1_pr_w3'*(y3>0)  		
							+(lngamma(y4+1/`a1_tr_w4') -lngamma(1/`a1_tr_w4')	- lngamma(y4+1) - log((1+`a1_tr_w4'*exp(`b1_tr_w4'))^(1/`a1_tr_w4')-1) -y4*log(1+exp(-`b1_tr_w4')/`a1_tr_w4')) * (y4>0) 
							- log(exp(`b1_pr_w4') +1)   + `b1_pr_w4'*(y4>0)  ;
    	quietly replace `f_2' =	  (lngamma(y1+1/`a2_tr_w1') -lngamma(1/`a2_tr_w1')  - lngamma(y1+1) - log((1+`a2_tr_w1'*exp(`b2_tr_w1'))^(1/`a2_tr_w1')-1) -y1*log(1+exp(-`b2_tr_w1')/`a2_tr_w1')) * (y1>0) 
							- log(exp(`b2_pr_w1') +1)   + `b2_pr_w1'*(y1>0)  
							+(lngamma(y2+1/`a2_tr_w2') -lngamma(1/`a2_tr_w2')	- lngamma(y2+1) - log((1+`a2_tr_w2'*exp(`b2_tr_w2'))^(1/`a2_tr_w2')-1) -y2*log(1+exp(-`b2_tr_w2')/`a2_tr_w2')) * (y2>0) 
							- log(exp(`b2_pr_w2') +1)   + `b2_pr_w2'*(y2>0)  
							+(lngamma(y3+1/`a2_tr_w3') -lngamma(1/`a2_tr_w3')	- lngamma(y3+1) - log((1+`a2_tr_w3'*exp(`b2_tr_w3'))^(1/`a2_tr_w3')-1) -y3*log(1+exp(-`b2_tr_w3')/`a2_tr_w3')) * (y3>0) 
							- log(exp(`b2_pr_w3') +1)   + `b2_pr_w3'*(y3>0)  		
							+(lngamma(y4+1/`a2_tr_w4') -lngamma(1/`a2_tr_w4')	- lngamma(y4+1) - log((1+`a2_tr_w4'*exp(`b2_tr_w4'))^(1/`a2_tr_w4')-1) -y4*log(1+exp(-`b2_tr_w4')/`a2_tr_w4')) * (y4>0) 
							- log(exp(`b2_pr_w4') +1)   + `b2_pr_w4'*(y4>0)  ;

	quietly replace `lnf' = log( `pi'*  exp(`f_1')   +   (1-`pi')*  exp(`f_2')   );

end ;
#delimit cr
