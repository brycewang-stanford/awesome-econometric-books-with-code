@ Approximate method for regression with ARCH model 
  (for section 7.3.6, model and results as in formula 7.49)
  for USD / DM with weighting as in proc pond(j) (see end of this file)
  October 1996
@

library pgraph;
graphset;

output file = archa.out reset;
output on;
format 8,4;

load yy[378,2] = excusdgm.dat;
nt = rows(yy);
dytt = yy[.,1]; @difference@
ytt = yy[.,2]; @level@

t = seqa(60,1/12,nt);
@"graph of ys ?";rep = cons;
if rep $/= "";
xy(t,ytt);
endif;@

@compute elements for likelihood function@
sdytt = stdc(dytt);
edytt = meanc(dytt);
kurt = 3*meanc(dytt^4)/(meanc(dytt^2)^2);
"mean and variance of dyt ";;edytt;;sdytt^2;;" kurtosis : ";;kurt;
dytt = dytt/sdytt;
ytt = ytt/sdytt;
"dyt and yt were scaled by :";;sdytt;

@ compute residuals@
yt = dytt[2:nt];
xt = ytt[1:nt-1]~dytt[1:nt-1];
nt = nt-1;
ut = yt - xt*invpd(xt'xt)*xt'yt;
k = cols(xt);
p = 3;

ucs = zeros(nt-p,1);
j = 1; do while j<=p;
    ucs = ucs + pond(j).*ut[p+1-j:nt-j]^2;
j=j+1; endo;

@readjust rows for likelihood@
ytt = yt[1+p:nt,.];
xtt = xt[1+p:nt,.];
t = t[p+1:nt];              @for graph of ht@


    omegainf  = 0.2;
    omegasup  = 0.65;
    alphainf = 0.3;
    alphasup = 1.3;

    npts = 33;

"        Integration by Simpson in ";;npts;;"  points";
" integration limits inf and sup for alpha : ";;alphainf;;alphasup;
" integration limits inf and sup for omega : ";;omegainf;;omegasup;
" number of lags on u^2                 : ";;p;
"";
"";
    call simp2(alphainf,alphasup,omegainf,omegasup,npts);

end;

proc(0) = simp2(cainf,casup,gainf,gasup,npts);
    @alpha = ca, omega = ga@
    clearg xf,i,j,intg,rep,nptg,nptc;
    clearg isga,hga,gas,ga,isg,ega,vga,mga;
    clearg isca,hca,cas,ca,isc,eca,vca,mca,cov,corr;
    clearg eht,vht,castrc,kurts,ekurt;
    clearg sht, yls,xls,mls,mlsi,bls,sls,cbl,cbbl,cml,csl,xfij,et;

    cbl = zeros(k,1); cbbl = zeros(k,k); cml = zeros(k,k); csl = 0;

    nptg = npts;
    nptc = npts;
    xf = zeros(nptg,nptc);
    output off;

@               simpson rule over ga and ca @

    isga = (1|reshape(4~2,nptg-2,1)|1);
    hga = (gasup-gainf)/(nptg-1);
    gas = seqa(gainf,hga,nptg);

    isca = (1|reshape(4~2,nptc-2,1)|1);
    hca = (casup-cainf)/(nptc-1);
    cas = seqa(cainf,hca,nptc);

    et = hsec;
    ga = gainf;
    i = 1; do while i <= nptg;
    isg = isga[i];
    @signal while waiting@ ga;;

        ca = cainf;
        j = 1; do while j <= nptc;
        isc = isca[j];
        sht =  sqrt(ga + ca*ucs);
        yls = ytt./sht;
        xls = xtt./sht;
        mls = xls'xls;
        mlsi = invpd(mls);
        bls = mlsi*xls'yls;
        sls = (yls'yls - bls'mls*bls);

        xfij = exp( -sumc(ln(sht)) -0.5*ln(det(mls)) -0.5*sls );
        xf[i,j] = xfij;

        cbl  = cbl  + bls*xfij*isg*isc;
        cbbl = cbbl + bls*bls'xfij*isg*isc;
        cml  = cml  + mlsi*sls*xfij*isg*isc;
        csl  = csl  + sls*xfij*isg*isc;

        ca = ca+hca;
        j = j+1; endo;
    ga = ga+hga;
    i = i+1; endo;
"";

    intg = sumc(sumc(xf.*isga).*isca)*hca*hga/9;
    xf = xf/intg;

    cbl = cbl*hga*hca/(9*intg);
    cbbl = cbbl*hga*hca/(9*intg);
    cml = cml*hga*hca/(9*intg*(nt-2));
    csl = csl*hga*hca/(9*intg*(nt-2));

    eca = sumc(sumc(xf.*isga).*isca.*cas)*hca*hga/9;
    vca = sumc(sumc(xf.*isga).*isca.*cas.*cas)*hca*hga/9;
    vca = vca-eca^2;
    mca = sumc(xf.*isga)*hga/3;

    ega = sumc(sumc(xf.*isga.*gas).*isca)*hca*hga/9;
    vga = sumc(sumc(xf.*isga.*gas.*gas).*isca)*hca*hga/9;
    vga = vga-ega^2;
    mga = sumc(xf'.*isca).*hca/3;

    cov = sumc(sumc(xf.*isga.*gas).*isca.*cas)*hca*hga/9;
    cov = cov-ega*eca;
    eht = ega + eca*ucs;
    vht = vga + 4*vca*ucs^2 + 4*cov*ucs;

    castrc = cas.*(cas.<sqrt(1/3));
    kurts = 3*(1+castrc).*(1-castrc)./(1-3*castrc^2);
    ekurt = sumc(sumc(xf.*isga).*isca.*kurts)*hca*hga/9;

    et = (hsec-et)/100;

output on;
    "Elapsed time in seconds: ";;et;
    "E(bl|y)   = ";;cbl';
    "EC(bl|y)  = ";;sqrt(diag(cml+cbbl-cbl*cbl'))';
    "t-stat   = ";;(cbl./sqrt(diag(cml+cbbl-cbl*cbl')))';
    "E(sig2|y)      = ";;csl;
    "Schwarz        = ";;ln(csl)+(k/nt+1)*ln(nt);


    "E(alpha|y)         = ";;eca;
    "Sd(alpha|y)        = ";;sqrt(vca);
    "E(omega|y)         = ";;ega;
    "Sd(omega|y)        = ";;sqrt(vga);
    "Cov(alpha,omega|y) = ";;cov;;"  Corr(alpha,omega|y) = ";;
                                                       cov/(sqrt(vca*vga));
    "Kurtosis (truncated) = ";;ekurt;
" ";

    "Graphs (return = no)";;rep = cons;"";
    if rep $/= "";
        title("posterior density of omega");
        xy(gas,mga);
        title("posterior density of alpha");
        xy(cas,mca);
        title("posterior expetation of ht");
        xy(t,eht);
/*
    _pnumht = 0.12;
@   _pdate = "";@
@   _pview = {1, 600, 400, 500};@
    _ptitlht = 0.18;
    _ptek= "garch.tkf";
    view(-20,20,20);
    gas=reshape(gas,nptg,1); cas=reshape(cas,1,nptc);
        xlabel("alpha");
        ylabel("omega");
    surface(cas,gas,xf);
*/
endif;

/*
"Gnuplot files (return = no)";;rep = cons;"";
    if rep $/= "";
output file = fig2c9.dat reset;
output on; screen off;

    ga = gainf;
    i = 1; do while i <= nptg;
        ca = cainf;

        j = 1; do while j <= nptc;

        ca;; ga;; xf[i,j];

        ca = ca+hca;
        j = j+1; endo;
    ga = ga+hga;
    "";
    i = i+1; endo;

output off;

@ for marginal of alpha (test no arch)@
output file = fig3c9.dat reset;
output on;
(cas')~mca;
output off;

@ for marginal of ht @
output file = fig4c9.dat reset;
output on;
t~eht;
output off; screen on;

endif;
*/

retp;
endp;


proc pond(j);
    retp( 2*(p+1-j)/(p*(p+1)) );
endp;

