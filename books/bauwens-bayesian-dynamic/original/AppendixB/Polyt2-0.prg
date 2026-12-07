/* Generation of poly-t 2-0: 
   Poly-t is written:
   [1+(b-b1)'M1(b-b1)]^(-nu1/2)*[1+(b-b2)'M2(b-b2)]^(-nu2/2)
   One must provide nu1 and nu2, the DOUBLE of each exponent 
*/

/* data of example 1 in CORE DP 8214 (Bauwens and Richard) 
   Moments of this poly-t 2-0 are (see CORE DP8214, page 18)
   exp. 1.724     -0.2853
   s.d. 0.513      0.0985
   var-cov. matrix:
        0.2636    -0.03394
       -0.03394    0.009702
*/
@library pgraph;@

k = 2;
m1 = {1 3.9284432 , 3.9284432 21.730347};
b1 = {2.2426679, -0.40775998};
s1 = 4.6746695;
m1 = m1/s1;
nu1 = 20;

m2 = {1 2.9114797, 2.9114797 34.534506};
b2 = {1.5654765, -0.24933119};
s2 = 5.7139571;
m2 = m2/s2;
nu2 = 20;

"Parameters of poly-t 2-0";
"nu1 nu2";;nu1~nu2;
"b1 b2";;b1~b2;
"m1";;m1;
"m2";;m2;


@* Tabulate distribution function cdf of c at m points given in c from density given in g *@

@ initialisations @
m=101;                          @number of points for integration@
step = 1/(m-1);                     @increment@
w = .5 | reshape(1,m-2,1) | .5; @weights for trapezoidal rule@                            
c = zeros(m,1);
c = seqa(0,step,m);             @abcissae of c for integration@
g = zeros(m,1);
cdf = zeros(m,1); 
l1 = nu1/2 - 1;
l2 = nu2/2 - 1;
nu = nu1+nu2-k;
nuh = nu/2;

@ compute g at c @
i = 1;
do while i <= m;
   ci = c[i,1];
   mcinv = invpd(ci*m1 + (1-ci)*m2);
   mcbc = ci*m1*b1 + (1-ci)*m2*b2;
   bc = mcinv*mcbc;
   sc = ci*(1+b1'm1*b1) + (1-ci)*(1+b2'm2*b2) - bc'mcbc;
   @note: detl is the determinant of argument of invpd above @
   g[i,1] = ci^l1 * (1-ci)^l2 / (sqrt(detl)*sc^nuh);
   @note: irrelevant constants in g are neglected @
   i = i+1;
endo;

@ compute cdf by trapezoidal rule @

som = g + lag1(g);
som[1] = 0;
cdf = 0.5*step*cumsumc(som);
intg = cdf[m];
g = g/intg; @normalization of density@
cdf = cdf/intg;
@title("Density of c");
xy(c,g);
title("CDFof c");
xy(c,cdf);@


@* Drawing of poly-t 2-0 *@

n = 100000;
"number of draws";;n;
b = zeros(n,k); @ this matrix stores the draws @

rndseed 135791;
timestr(0);
j = 1; 
do while j <= n;
    @ draw c @
	   @ draw a uniform number between 0 and 1] @
	   u = rndu(1,1);   
	   @ now find between which values to interpolate @
	   i = indnv(1,cdf.>u);   
	   @ and interpolate linearly @
	   cdfp = cdf[i-1];
	   cd = c[i-1] + (u-cdfp)*step/(cdf[i]-cdfp);	
	@ compute parameters of Student of x given cd @
	   mcinv = invpd(cd*m1 + (1-cd)*m2);
	   mcbc = cd*m1*b1 + (1-cd)*m2*b2;
	   bc = mcinv*mcbc;
	   sc = cd*(1+b1'm1*b1) + (1-cd)*(1+b2'm2*b2) - bc'mcbc;
	@ generation of conditional Student-bc,sc,Mc,nu)
	  notice the transpose applied to chol, so that the result
	  is LOWER triangular (mind the chol routine of Gauss) @
	  cholimi = chol(mcinv)';
     	  x = bc + cholimi*rndn(k,1)/sqrt(ahrens(nuh,2/sc));
	  b[j,.] = x';
    j = j+1; 
endo;
timestr(0);
"";

@* Compute moments of draws *@

"Expectations = ";;meanc(b);
"Standard deviations = ";;stdc(b);
"Variance-covariance matrix";;vcx(b);
"Correlation matrix";;corrx(b);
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