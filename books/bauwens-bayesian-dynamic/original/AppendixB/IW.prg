/*
  Draw of Inverted Wishart IW_q(I,nu) (of dimension q)
*/

nt = 1000; @number of draws asked for@
q = 3;
nu = 5;
x = zeros(nt,q*(q+1)/2);
ii = 1; do while ii<=nt;
    x[ii,.] = vech(iw(q,nu))';
ii = ii+1; endo;
"Inverted Wishart with S = Identity and nu =";;nu;

"Theoretical expectation";
ew = eye(q)/(nu-q-1);
ew;
"Number of draws = ";;nt;
"Empirical expectation";
xpnd(meanc(x));
end;

proc IW(q,nu);
/*
  Draw IW_q(I,nu)
  Algoritm of section B.4.4 of BIDEM (pp 320-321)
*/
    local w,sw,e,wlt;
    local i;
    w = zeros(q,q);

    i = q; 
	do while i >= 1;
        sw = sqrt( 1/chi2(nu+i-q) );
        w[i,i] = sw;
        if i == q;
            goto next;
        endif;

        e = seqa(i+1,1,q-i);
        wlt = submat(w,e,e);
        w[e,i] = sw*wlt*rndn(q-i,1);
    
		next:
    	i = i-1; 
	endo;

    retp(w*w');
endp;

proc chi2(nu);
/*
 Draw Chi-squared distribution with 'nu' degrees of freedom
 Appendix B.2.3 of BIDEM (p 316)
 Algorithm of Rubinstein (pages 93-94)
*/
    local k2,k2i;

    if nu > 30;
      retp( (rndn(1,1)+sqrt(2*nu-1))^2/2 );
    endif;

    k2 = nu/2;
    k2i = int(nu/2);
    if k2 == k2i;
        retp( -2*ln(prodc(rndu(k2,1))) );
      else;
        retp( -2*ln(prodc(rndu(k2,1))) + rndn(1,1)^2);
    endif;

endp;