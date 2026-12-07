/*
Simulate Gamma(a,b) distribution
and check first two moments
*/

a = 10;
b = 1;
@rndseed 13579;@
nt = 10000;
x = zeros(nt,1);
i = 1; do while i <=nt;
    x[i] = ahrens(a,b);
    i = i+1; endo;

"Gamma with alpha = ";;a;;"  and beta = ";;b;
"Exact Mean and Variance = ";;a*b;;a*b*b;
"Number of draws = ";;nt;
"Estimated Mean and Variance";
meanc(x);;vcx(x);
end;

proc ahrens(a,b);
/*
  Draw of G(a,b) distribution by Ahrens's simplified method
  Appendix B.2.2 of BIDEM (p 316, section B.2.2, last algorithm)
  see Knuth p 129, see also Numerical recipes p 292
*/
    local a1,s2a1,y,x,v,e;
    a1 = a-1;
    s2a1 = sqrt(2*a-1);
    un:
    y = tan(pi*rndu(1,1));
    x = s2a1*y+a1;
    if x<0;
        goto un;
    endif;
    v = ln(rndu(1,1));
    if v <= ln(1+y^2)+a1*ln(x/a1)-y*s2a1;
        retp(x*b);
    endif;
    goto un;
endp;