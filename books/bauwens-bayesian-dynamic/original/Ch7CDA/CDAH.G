/* This program does the calculations reported in 
   Bauwens, Lubrano, Richard (pages 202-203, section 7.2.4), precisely 
   as described in the last paragraph of  p 203.

   NB: these results are related to those reported in Table 3,
   column Workday (Common Precision) of the paper:
   Bauwens L., Fiebig, D.G. and Steel M.F. (1994). Estimating end-use demand: a
   Bayesian approach. Journal of Business and Economic Statistics, 12, 221-231.
   Instead of the variance being proportional to DTOT as in that paper, 
   in this program, the variance is prioportional to DTOT**gamma where 
   gamma is a parameter to be estimated (i.e. it was fixed equal to 1 in the paper) 
*/

library pgraph,maxlik;
graphset;
fonts ("simplex complex microb simgrma");
output file = cdawd.out reset;
datestr(0);;" at ";;timestr(0);
__title = "CDA (Common Precision Model, with heteroskedasticity)";
print $__title;
format 8,4;
rndseed 13579;


@* Load and transform data *@

load zu[282,20] = wd.asc; 		@working day data set@
@NB: for weekend data set, use we.asc@
z = zu[1:282,1 6 13:18 2 4 19 20 7:11 3 5 12];
@ "mean s.d. min max";;
meanc(z)~sqrt(diag(vcx(z)))~minc(z)~maxc(z); @
yu = z[.,1]/100;
xu = z[.,2:20];
@ variable for heteroskedasticity @
dtot = xu[.,1]+xu[.,2]+xu[.,3]+xu[.,4]+xu[.,5]+xu[.,6]
      +xu[.,7]+xu[.,8]+xu[.,9]+xu[.,10]+xu[.,11];
xu = xu/100;
k = cols(xu);
nobs = rows(yu);
nu = nobs-k;


@* Tabulate posterior of gamma *@

gainf = 0.5;          			 @lower bound@
gasup = 1.3;                      	 @upper bound@
M=66;                             	 @number of points for integration@
wt = .5 | reshape(1,m-2,1) | .5;  	 @weights for trapezoidal rule (see drawi)@
step = (gasup-gainf)/(m-1);       	 @increments@
gagr = seqa(gainf,step,m);        	 @abcissae for integration@
fi = zeros(m,1);                  	 @function values@
i=1;
do while i<m+1;
   fi[i] = PO_GA(gagr[i]);
   i=i+1;
endo;
@ Trapezoidal rule @
som = fi + lag1(fi);
som[1] = 0;
cdf = 0.5*step*cumsumc(som);
intg = cdf[m];
cdf = cdf/intg;
fi = fi/intg;
som = wt.*fi.*gagr;
ega = step*sumc(som);
vga = step*sumc(som.*gagr) - ega^2;
@* to check *@
@"gamma fi cdf";;gagr~fi~cdf;@
"Exp. and s.d. of gamma";;ega~sqrt(vga);
@var = cons;@
window(2,2,0);
setwind(1);
title("Pdf of gamma"); xy(gagr,fi);
setwind(3);
title("Cdf of gamma"); xy(gagr,cdf);
endwind;


@* Draws of posterior *@

n = 2000;                      		@number of draws to be accepted@
draw = zeros(n,k+1);             	@table of draws@
nr = 0;                          	@rejected draws@
j = 1;
@datestr(0);;" at ";;timestr(0);@

do while j <= n;

@ draw gamma by inverting its cdf @

  u = rndu(1,1);                 	@draw cdf as uniform on (0,1)@
  i = indnv(1,cdf.>u);           	@find between which values to interpolate@
  cdfp = cdf[i-1];               	@and interpolate linearly@
  ga = gagr[i-1] + (u-cdfp)*step/(cdf[i]-cdfp);

@ draw beta given gamma from conditional Student @

  @ weight data matrices for heteroskedasticity @
  w = 1/sqrt(dtot^ga);
  y = yu.*w;
  x = xu.*w;
  @ parameters of Student conditional posterior of beta @
  xx = x'x;
  xxi = invpd(xx);
  detmi = 1/DETL;
  b = xxi*x'y;
  s = y'y-b'xx*b;
  cholmi = chol(s*xxi/nu)';
  @ draw  of Student @
  redraw:
  dri = studt(1,b,cholmi,nu,k)'; 	@result is 1xk vector@
@ NB: you can commment the next 3 instructions to avoid rejection and truncation @
  if prodc((dri[2:11] .> 0)') == 0;	@rejection if one draw is negative for any of 10 coefficients@
     nr = nr+1; goto redraw;
  endif;

  draw[j,.] = dri~ga;
  j = j+1;
endo;

"global rejection rate: ";;100*nr/(n+nr);;" out of ";;n+nr;; " total draws";
"number of draws for following results";;rows(draw);
ep = meanc(draw);
var = vcx(draw);
sd = sqrt(diag(var));
correl = corrvc(var);
in = seqa(1,1,rows(ep));
"truncated exp. and s.d.of beta, and correlation between gamma and beta";;in~ep~sd~correl[.,k];
datestr(0);;" at ";;timestr(0);

END;


proc PO_GA (ga);
@* computes the value of the posterior kernel of gamma at 'ga' *@

  @ weight data matrices @
  w = 1/sqrt(dtot^ga);
  y = yu.*w;
  x = xu.*w;
  @ parameters of Student conditional posterior @
  xx = x'x;
  xxi = invpd(xx);
  detmi = 1/DETL;
  b = xxi*x'y;
  s = y'y-b'xx*b;
  retp (exp (sumc(ln(w))+0.5*ln(detmi)-nu*ln(s)/2) );
endp;


proc STUDT(R,b,cholmi,nu,k);
@* R draws of Student_k with mean b and variance nu/(nu-2)*M^{-1}
   cholmi must be equal to chol(M^{-1})' (transpose is crucial) *@

retp( b + cholmi*rndn(k,R)/sqrt(chi2(nu)/nu) );
endp;


proc CHI2(nu);
@* Algorithme dans Rubinstein page 93-94 *@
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

