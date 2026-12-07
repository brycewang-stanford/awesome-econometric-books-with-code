/*
Griddy-Gibbs for GARCH model Student distribution
model and results as in formula (7.64) 
Trapezoidal rule for integration in simulation
Inference for USD / DM 
Modified by Michel Lubrano February 1996
*/

library pgraph,maxlik;
#include maxlik.ext
maxset;
fonts ("simplex complex microb simgrma");

OUTPUT file = ggarchs.out reset;
output on;
format 8,4;

datestr(0);;" at ";;timestr(0);

load yy[378,2] = excusdgm.dat;
nt = rows(yy);
dytt = yy[.,1]; @differences@
ytt = yy[.,2];  @levels@

@ compute kurtosis@
sdytt = stdc(dytt);
edytt = meanc(dytt);
kurt = 3*meanc(dytt^4)/(meanc(dytt^2)^2);
"mean and variance of dyt  ";;edytt;;sdytt^2;;"  kurtosis : ";;kurt;

dytt = dytt/sdytt;
ytt = ytt/sdytt;
"dyt and yt were scaled by : ";;sdytt;

@compute elements for likelihood function@
dyt = dytt[2:nt];
yt1 = ytt[1:nt-1];
dyt1 = dytt[1:nt-1];
nt = nt-1;
"   nt = ";;nt;

dep = vcx(dyt[1:30]);
omega = 0.16;
alpha = 0.11;
beta = 0.83;
nu = 2.18;
mu =  0.0034;
rho = -0.00045;
delta = 0.30;
@_mlmiter = 30;@

"";"number of observations";;nt;
load bi;
name = {"omega","alpha","beta","nu","rho","delta"};


@ Maximum likelihood estimation with positivity constraints @

__output = 0;
bi = sqrt(omega)|sqrt(alpha)|sqrt(beta)|nu|rho|delta;
{bi,l,s,cov,retcode} = maxprt(maxlik(dyt,0,&lfgarch,bi));
jacd = 2*bi[1:3] | ones(3,1);
jac = diagrv(zeros(6,6),jacd);
bi[1:3] = bi[1:3]^2;
save bi;
varb = jac*cov*jac;
ecb = sqrt(diag(varb));
"";"MLE of natural parameters:";
"b    = ";;bi';
"St b = ";;ecb';
"";"correlation matrix";
corrvc(varb);


@ Posterior results by Gibbs sampling @

   @@@ initialisations @@@

k = rows(bi);                    @number of parameters@
nti = 1050;                      @number of draws (drawgg)@
ndrop = 50;                      @number of draws for warm up@
nps = 33;                        @number of points for Simpson integration@

@ initialisation for marginal densities @
/*
binf = {0.1e-2, 0.001,  0.50, -0.004, 0.10};
bsup = {0.20,   0.350,  1.00,  0.001, 0.50};
*/
binf = {0.1e-11, 0.05,  0.25, 1.2, -0.0004, 0.10};
bsup = {0.002,   0.7,   0.80, 3.0,  0.0004, 0.50};
is = (1|reshape(4 ~2,nps-2,1)|1);  @weights for Simpson rule@
dgrz = (bsup-binf)/(nps-1);        @increments@
grz = zeros(nps,k);                @abscissae for marginal densities@
i=1; do while i <= k;
  grz[.,i] = seqa(binf[i],dgrz[i],nps);
i=i+1; endo;

drawgg = zeros(nti,k);            @table of draws for final results@
espcond = zeros(nti,k);
varcond = zeros(nti,k);
marg = zeros(nps,k);

ffc  = zeros(nps,k);
fc = zeros(nps,1);
som = zeros(nps,1);

   @@@ Gibbs loop @@@

datestr(0);;" at ";;timestr(0);
output off;
scrl = csrlin;
scrc = csrcol;
et = hsec;
b = bi;
inti = 1; do while inti <= nti;

    jk=1; do while jk <= k;
      gz = grz[.,jk];
      dgz = dgrz[jk];
      fc = condi(jk,b,gz);

      intg = sumc(fc.*is)/dgz/3;
      fc = fc/intg;
      ebc = sumc(fc.*gz.*is)/dgz/3;
      vbc = sumc(fc.*gz.*gz.*is)/dgz/3;
      vbc = vbc-ebc*ebc;
      espcond[inti,jk] = ebc;
      varcond[inti,jk] = vbc;
      ffc[.,jk] = fc;

      b[jk] = drawi(fc,gz,dgz);

    jk = jk+1; endo;

    drawgg[inti,.] = b';           @assign draw inti to table of draws@
    marg = marg + ffc;             @adding up of (normalized) conditionals@
    @locate scrl,scrc; inti;;nti;@

inti = inti + 1; endo;
"";
et = (hsec - et)/100;
output on;
" Elapsed time in seconds : ";; et;
" Elapsed time in minutes : ";; et/60;
datestr(0);;" at ";;timestr(0);

save drawgg;
save espcond;
save varcond;
save marg;
save grz;

ebnum = meanc(drawgg[ndrop+1:nti,.]);
ebana = meanc(espcond[ndrop+1:nti,.]);
vbana = meanc(varcond[ndrop+1:nti,.]) + diag(vcx(espcond[ndrop+1:nti,.]));
povcov = vcx(drawgg[ndrop+1:nti,.]);
marg = marg/nti;

"";"Posterior results by Gibbs:";
"initial value and integration bounds";;bi~binf~bsup;
"Integration with ";;nps;;" points";
"number of draws used for results";;nti-ndrop;
"posterior means (num, ana) and st. dev.";;
ebnum~ebana~sqrt(diag(povcov))~sqrt(vbana);
@"posterior correlation matrix";;corrvc(povcov);@

ti = seqa(ndrop,1,nti-ndrop+1);
cum1 = (cumsumc(drawgg[ndrop:nti,0])./ti
    -meanc(espcond[ndrop:nti,.])')./stdc(espcond[ndrop:nti,.])';
cum2 = (cumsumc(espcond[ndrop:nti,.])./ti
    -meanc(espcond[ndrop:nti,.])')./stdc(espcond[ndrop:nti,.])';

_pcross = 1;

begwind;
window(3,3,0);
jk = 1; do while jk <= k;
    setwind(jk);
    title(name[jk]);
    xy(ti,cum1[.,jk]~cum2[.,jk]);
jk = jk+1; endo;
endwind;

begwind;
window(3,3,0);
jk = 1; do while jk <= k;
    setwind(jk);
    title(name[jk]);
    xy(grz[.,jk],marg[.,jk]);
jk = jk+1; endo;
endwind;

end;

proc condi(j,b,gz);

   @conditional posterior of parameter i evaluated at nps values in gz,
   conditionally on values of other parameters given in bc
   result is a vector of nps values@

  local bc,i;
  bc = b;
  i=1; do while i <= nps;
    bc[j] = gz[i];
    fc[i] = lrd(bc);
  i=i+1; endo;
  retp(fc);
endp;

proc drawi(fc,gz,dgz);
@   tabulate distribution function cdf at m points given in gz, from density
    given in pdf at nps points, and draws a single realization of the
    random variable by inverting the distribution numerically @

    clearg som,cdf,cdfi,cdfi1,ip,draw,uc;

    som = fc + lag(fc); @application de la regle du trapeze@
    som[1] = 0;
    cdf = cumsumc(som);
    cdf = cdf/cdf[nps];
    uc = rndu(1,1);
    ip = indnv(1,cdf.>uc);
    cdfi = cdf[ip];
    cdfi1 = cdf[ip-1];
    @ and interpolate linearly @
    draw = gz[ip-1] + (uc-cdfi1)*dgz/(cdfi-cdfi1);
retp (draw);

endp;


proc lrd(b);
  @posterior density of garch with student and asymetry@
  local uc,u1,uq,uq1,id,nu1,nuh,omega,alpha,beta,nu,mu,rho,delta;
  clearg ht,fct;

  omega  = b[1];
  alpha = b[2];
  beta   = b[3];
  nu     = b[4];
  rho   = b[5];
  delta = b[6];

  uc = dyt - rho*yt1 - delta*dyt1;
  uq = uc[2:nt]^2;
  u1 = uc[1:nt-1];
  uq1 = uc[1:nt-1]^2;
  id = u1.>0;

  ht = recserar(omega+alpha*uq1,dep,beta);

  nu1 = (nu+1)/2;
  nuh = nu*ht;
  fct = lngam(nu1) - lngam(nu/2) -0.5*ln(nuh) - nu1*ln(1+uq./nuh);

  retp( exp(sumc(fct)) );

endp;

proc lfgarch(b,dyt);

   @likelihood evaluation at teta for each data in dyt
   Student distribution
   result is a vector (value of LF for each row of dyt)@


  local uc,u1,uq,uq1,id,nu1,nuh,omega,alpha,beta,nu,mu,rho,delta;
  clearg ht,fct;

  omega  = b[1]^2;
  alpha = b[2]^2;
  beta   = b[3]^2;
  nu     = b[4];
  rho   = b[5];
  delta = b[6];

  uc = dyt - rho*yt1 - delta*dyt1;
  uq = uc[2:nt]^2;
  u1 = uc[1:nt-1];
  uq1 = uc[1:nt-1]^2;
  id = u1.>0;

  ht = recserar(omega+alpha*uq1,dep,beta);

  nu1 = (nu+1)/2;
  nuh = nu*ht;
  fct = lngam(nu1) - lngam(nu/2) -0.5*ln(nuh) - nu1*ln(1+uq./nuh);

  retp (fct);
endp;

proc lag(x);
    local y;
    y = shiftr(x',1,0);
    retp(y');
endp;

/*
** changed to compute lngamma 9th february 1996
** LNFACT.SRC
** (C) Copyright 1988-1992 by Aptech Systems, Inc.
** All Rights Reserved.
**
** Purpose:    Computes the natural log of the factorial function
**
** Format:     y = LNFACT( x );
**
** Input:      x -- NxK matrix. All elements must be non-negative.
**
** Output:     y -- NxK matrix containing the natural log of the factorials of
**                  each of the elements of x.
**
** Remarks:    For integer x in the range from 1 to 172, this is
**             (approximately) ln(x!). However, the computation is done
**             using using a formula, and the function is defined for
**             non-integer x.
**
**             In most formulae in which the factorial operator appears it
**             is possible to avoid computing the factorial directly, and
**             to use LNFACT instead. The advantage of this is that LNFACT
**             does not have the overflow problems that ! has.
**
**             For x >= 1, this function has at least 6 digit accuracy,
**             for x > 4 it has at least 9 digit accuracy, and for x > 10
**             it has at least 12 digit accuracy. For 0 < x < 1, accuracy
**             is not known completely but is probably at least 6 digits.
**
**             Sometimes log gamma is required instead of log factorial.
**             These are related by:
**
**                  lngamma( x ) = lnfact( x - 1 );
**
**             This function can be converted into lngamma by removing the
**             statement x = x + 1 at the top of the proc. Alternatively,
**             lngamma can be defined in terms of lnfact using the above
**             relationship.
**
** Technical
** Notes:     For x > 1, Stirling's formula is used. For 0 < x <= 1,
**            ln( gamma( x ) ) is used.
**
** See Also:  GAMMA, !
*/

proc lngam(x);
    local x2,x3,ys,yp,mask,brkpnt;
    brkpnt = 1;     /* for x below this, use direct computation */

    /* check for complex input */
    if iscplx(x);
        if hasimag(x);
            errorlog "ERROR: Not implemented for complex matrices.";
            end;
        else;
            x = real(x);
        endif;
    endif;

    if not (x >= 0);        /* some negative x's */

        errorlog "ERROR: Arguments must all be non-negative.";
        end;

    endif;

/*    x = x + 1;       if this is removed, the function computes ln gamma  */
    brkpnt = brkpnt + 1;

    if (x > brkpnt);        /* all x's greater than this -- use stirling's
                            :: approx.
                            */

        gosub stirling;
        retp( ys );

    elseif (x <= brkpnt);           /* all x's less than this -- use
                                    :: ln(gamma)
                                    */

        gosub lngamma;
        retp( yp );

    else;           /* some x's of each type -- combine estimates */

        gosub stirling;
        gosub lngamma;
        mask = (x .> brkpnt);
        retp( ys.*mask + yp.*(.not mask) );

    endif;
/* ----------------- subroutines follow ----------------------- */
stirling:

    /* stirling's approx */
    x2 = x.*x;
    x3 = x.*x2;
    ys = 0.5 * ln(2*pi) + (x - 0.5) .* ln(x) - x + 1./(12.*x) - 1./(360.*x3)
        + 1./(1260.*x3.*x2) - 1./(1680.*x3.*x2.*x2) +
        1./(1188.*x3.*x2.*x2.*x2);
    return;
lngamma:

    yp = ln( gamma(x) );
    return;

endp;


