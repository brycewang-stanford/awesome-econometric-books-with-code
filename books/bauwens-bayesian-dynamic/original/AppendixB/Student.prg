proc student(k,b,cholimi,nu);
/*
  Draw Student distribution of dimension 'k', with
  'nu' degrees of freedom (> 2), with mean 'b', and 
  variance-covariance matrix = nu/(nu-2)*s*M^{-1} where s and M 
  are the other parameters of the Student distribution.
  
  The calling program should provide directly 'cholimi', 
  which is the Cholesky factorization of the 
  variance-covariance matrix. In Gauss, this can be programmed as 
  colimi = chol( nu/(nu-2)*s*invpd(M) )' ;
  (the transposition makes it lower triangular 
  (mind the chol procedure of Gauss)
  First algorithm given in section B.4.2 of BIDEM (p 320)
*/
   local x;
   @k = rows(b);@
   x = b + cholimi*rndn(k,1)/sqrt(chi2(nu)/(nu-2));
   retp(x);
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