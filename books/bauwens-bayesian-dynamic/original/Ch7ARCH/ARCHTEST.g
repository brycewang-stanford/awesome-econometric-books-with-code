/*
  Heteroskedasticity test of Section 7.6.3 of book (p 229)
  Exchange rate data for USD / GM data with ARCH
*/

format 8,4;
datestr(0);;" at ";;timestr(0);

load yy[378,2] = excusdgm.dat;
nt = rows(yy);
dytt = yy[.,1]; @differences@
ytt = yy[.,2];  @levels@

@ rescaling data @
sdytt = stdc(dytt);
dytt = dytt/sdytt;
ytt = ytt/sdytt;
"dyt and yt were scaled by : ";;sdytt;

@ compute residuals @

yt = dytt[2:nt];
xt = ytt[1:nt-1]~dytt[1:nt-1];
nt = nt-1;
mx = xt'xt;
u2t = (yt - xt*invpd(mx)*xt'yt)^2;

Pxtt = zeros(nt,1);
i = 1; do while i<=nt;
    Pxtt[i,1] = xt[i,.]*mx*(xt[i,.]');
i = i+1; endo;
"   nt = ";;nt;

p = 3; @ number of included lags of squared residuals @
dp = 1;
yt = u2t[1+p:nt];
xt = Pxtt[1+p:nt];
xt = (xt-meanc(xt))/stdc(xt);
i = dp; do while i<=p;
    xt = xt~u2t[p+1-i:nt-i];
i = i+1; endo;
call ols("",yt,xt);

ei = ones(2+p,1);
ei[1] = 0;
ei[2] = 0;
call ftest(yt,ones(nt-p,1)~xt,ei);

end;

proc(0) = ftest(y,x,ei);

/* F-test of nullity of coefficients ei of regression of y on x
   ei is a logical vector: nullity of elemnets set to 1 is tested
*/

    clearg nt,k,k2,mx,mx1,b,ss,d,m22,nei,m21,m11,md,f;

    nt = rows(y);
    k = cols(x);
    k2 = sumc(ei);
    mx = x'x;
    mx1 = invpd(mx);
    b = mx1*x'y;
    ss = y'y - y'x*mx1*x'y;

    d = selif(b,ei);
    m22 = selif(selif(mx,ei)',ei);
    nei = .NOT ei;
    m21 = selif(selif(mx,nei)',ei);
    m11 = selif(selif(mx,nei)',nei);
    md = m22-m21*invpd(m11)*(m21');
    f = d'md*d*(nt-k)/k2/ss;
    "F(";;k2;;",";;nt-k;;") = ";;f;

endp;

