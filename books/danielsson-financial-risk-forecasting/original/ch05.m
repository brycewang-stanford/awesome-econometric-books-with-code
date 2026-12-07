% ---- Listing 5.1/5.2: Download stock prices
stocks = csvread('stocks.csv',1,0);
p1 = stocks(:,1);             % consider first two stocks
p2 = stocks(:,2); 
y1=diff(log(p1));             % convert prices to returns
y2=diff(log(p2));
y=[y1 y2];
T=length(y1);
value = 1000;                 % portfolio value
p = 0.01;                     % probability

% ---- Listing 5.3/5.4: Univariate HS
ys = sort(y1);   % sort returns
op = ceil(T*p);  % p percent smallest, rounded up to meet VaR probability requirement
VaR1 = -ys(op)*value

% ---- Listing 5.5/5.6: Multivariate HS
w = [0.3; 0.7];    % vector of portfolio weights
yp = y*w;          % portfolio returns
yps = sort(yp);
VaR2 = -yps(op)*value

% ---- Listing 5.7/5.8: Univariate ES
ES1 = -mean(ys(1:op))*value

% ---- Listing 5.9/5.10: Normal VaR
sigma = std(y1); % estimate volatility
VaR3 = -sigma * norminv(p) * value

% ---- Listing 5.11/5.12: Portfolio normal VaR
sigma = sqrt(w' * cov(y) * w); % portfolio volatility
VaR4 = - sigma * norminv(p) *  value

% ---- Listing 5.13/5.14: Student-t VaR
scy1=y1*100;          % scale the returns
res=mle(scy1,'distribution','tlocationscale');
sigma1 = res(2)/100;  % rescale the volatility
nu = res(3);
VaR5 = - sigma1 * tinv(p,nu) * value

% ---- Listing 5.15/5.16: Normal ES
sigma = std(y1);
ES2=sigma*normpdf(norminv(p))/p * value

% ---- Listing 5.17/5.18: Direct integration ES
VaR = -norminv(p);
ES = -sigma*quad(@(q) q.*normpdf(q),-6,-VaR)/p*value

% ---- Listing 5.19/5.20: MA normal VaR
WE=20;
for t=T-5:T
    t1=t-WE+1;
    window=y1(t1:t);  % estimation window
    sigma=std(window);
    VaR6 = -sigma * norminv(p) * value
end

% ---- Listing 5.21/5.22: EWMA VaR
lambda = 0.94;	
s11 = var(y1(1:30)); % initial variance
for t = 2:T	
    s11 = lambda * s11  + (1-lambda) * y1(t-1)^2;
end
VaR7 = -norminv(p) * sqrt(s11) * value

% ---- Listing 5.23/5.24: Three-asset EWMA VaR
s = cov(y);               % initial covariance
for t = 2:T
    s = lambda * s +  (1-lambda) * y(t-1,:)' * y(t-1,:);
end
sigma = sqrt(w' * s * w); % portfolio vol
VaR8 = - sigma * norminv(p) * value

% ---- Listing 5.25/5.26: Univariate GARCH
[parameters,ll,ht]=tarch(y1,1,0,1);
omega = parameters(1)
alpha = parameters(2)
beta = parameters(3)
sigma2 = omega + alpha*y1(end)^2 + beta*ht(end) % calc sigma2 for t+1
VaR9 = -sqrt(sigma2) * norminv(p) * value
