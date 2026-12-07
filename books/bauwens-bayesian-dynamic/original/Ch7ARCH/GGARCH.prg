/*
  Griddy-Gibbs for regression with ARCH and normal distribution 
  (for section 7.3.6 of book, model and results as in formula 7.48)
  Inference for USD / DM with weighting as in proc pond(j) (see end of this file)
  Modified by Michel Lubrano in July 96
*/

library pgraph,maxlik;
#include maxlik.ext
maxset;
fonts ("simplex complex microb simgrma");

OUTPUT file = ggarch.out reset;
format 8,4;
datestr(0);;" at ";;timestr(0);

load yy[378,2] = excusdgm.dat;
nt = rows(yy);
dytt = yy[.,1]; @differences@
ytt = yy[.,2];  @levels@

@ Compute kurtosis kurtosis@
sdytt = stdc(dytt);
edytt = meanc(dytt);
kurt = 3*meanc(dytt^4)/(meanc(dytt^2)^2);
"mean and variance of dyt  ";;edytt;;sdytt^2;;"  kurtosis : ";;kurt;
dytt = dytt/sdytt;
ytt = ytt/sdytt;
"dyt and yt were scaled by : ";;sdytt;

@compute elements for likelihood function@

p = 3; @ordre de l'arch@
dyt = dytt[2:nt];
yt1 = ytt[1:nt-1];
dyt1 = dytt[1:nt-1];
nt = nt-1;
"   nt = ";;nt;

omega = 0.0013;
alpha = 0.43;
rho = 0;
delta = 0.29;
mu = 0;

"";"number of observations";;nt;
@load bi;@
name = {"omega","alpha","rho","delta"};

@ Maximum likelihood estimation with positivity constraints @

__output = 0;
bi = sqrt(omega)|sqrt(alpha)|rho|delta;
{bi,l,s,cov,retcode} = maxprt(maxlik(dyt,0,&lfgarch,bi));
jacd = 2*bi[1:2] | ones(2,1);
jac = diagrv(zeros(4,4),jacd);
bi[1:2] = bi[1:2]^2;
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
nti = 550;                       @number of draws (drawgg)@
ndrop = 50;                      @number of draws for warm up@
nps = 33;                        @number of points for Simpson integration@

@ initialisation for marginal densities @
binf = {0.22, 0.25, -0.004, 0.05};
bsup = {0.65, 1.30,  0.001, 0.55};

is = (1|reshape(4 ~2,nps-2,1)|1);  @weights of Simpson rule@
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

    j=1; do while j <= k;
      gz = grz[.,j];
      dgz = dgrz[j];
      fc = condi(j,b,gz);

      intg = sumc(fc.*is)/dgz/3;
      fc = fc/intg;
      ebc = sumc(fc.*gz.*is)/dgz/3;
      vbc = sumc(fc.*gz.*gz.*is)/dgz/3;
      vbc = vbc-ebc*ebc;
      espcond[inti,j] = ebc;
      varcond[inti,j] = vbc;
      ffc[.,j] = fc;

      b[j] = drawi(fc,gz,dgz);

    j = j+1; endo;

    drawgg[inti,.] = b';            @assign draw inti to table of draws@
    marg = marg + ffc;              @adding up of (normalized) conditionals@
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
window(2,3,0);
i = 1; do while i <= k;
    setwind(i);
    title(name[i]);
    xy(ti,cum1[.,i]~cum2[.,i]);
i = i+1; endo;
endwind;

begwind;
window(2,3,0);
j = 1; do while j <= k;
    setwind(j);
    title(name[j]);
    xy(grz[.,j],marg[.,j]);
j = j+1; endo;
endwind;

end;

proc condi(j,b,gz);
/*
   conditional posterior of parameter i evaluated at nps values in gz,
   conditionally on values of other parameters given in bc
   result is a vector of nps values
*/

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

    som = fc + lag(fc); @application of trapezoidal rule@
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
  @posterior density of arch@

  local uc,uq,ht,ycs,omega,alpha,rho,delta,mu,jj;

  omega = b[1];
  alpha = b[2];
  rho   = b[3];
  delta = b[4];

  uc = dyt - rho*yt1 - delta*dyt1;
  uq = uc^2;
  ycs = zeros(nt-p,1);
  jj = 1; do while jj<=p;
    ycs = ycs + pond(jj)*uq[p+1-jj:nt-jj];
  jj = jj+1; endo;
  ht = omega+alpha*ycs;

  retp (exp(sumc(-0.5*(ln(ht)+uq[p+1:nt]./ht))));

endp;

proc lfgarch(b,dyt);
/*
   likelihood evaluation at teta for each data in dyt
   Normal distribution
   result is a vector (value of LF for each row of dyt)
*/
   local uc,uq,ht,omega,alpha,rho,delta,mu,jj,ycs;

  omega = b[1]^2;
  alpha = b[2]^2;
  rho   = b[3];
  delta = b[4];

  uc = dyt - rho*yt1 - delta*dyt1;
  uq = uc^2;
  ycs = zeros(nt-p,1);
  jj = 1; do while jj<=p;
    ycs = ycs + pond(jj).*uq[p+1-jj:nt-jj];
  jj = jj+1; endo;
  ht = omega+alpha*ycs;

  retp (-0.5*(ln(ht)+uq[p+1:nt]./ht));
endp;

proc pond(jj);
/* 
    compute weights (see book: in formula 7.32, page 208)
*/
    retp( 2*(p+1-jj)/(p*(p+1)) );
endp;

proc lag(x);
    local y;
    y = shiftr(x',1,0);
    retp(y');
endp;

