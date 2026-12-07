proc chi2(nu);
/*
 Draw of Chi-squared distribution with 'nu' degrees of freedom
 Appendix B.2.3 of BIDEM (p 316)
 Algorithm of Rubinstein (pages 93-94)
*/
    local k2,k2i;

    if nu > 30;@ for large nu@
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