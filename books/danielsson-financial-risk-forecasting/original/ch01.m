% ---- Listing 1.1/1.2: Download S&P500 data
price = csvread('index.csv', 1, 0);
y=diff(log(price)); % calculate returns
plot(y)             % plot returns
title("S&P500 returns")

% ---- Listing 1.3/1.4: Sample statistics
mean(y)
std(y)
min(y)
max(y)
skewness(y)
kurtosis(y)
[h,pValue,stat]=jbtest(y);

% ---- Listing 1.5/1.6: ACF plots and the Ljung-Box test
subplot(1,2,1)
autocorr(y, 20)
subplot(1,2,2)
autocorr(y.^2, 20)
[h,pValue,stat]=lbqtest(y,'lags',20);          
[h,pValue,stat]=lbqtest(y.^2,'lags',20);

% ---- Listing 1.7/1.8: QQ plots
subplot(1,2,1)
qqplot(y)
subplot(1,2,2)
qqplot(y, fitdist(y,'tLocationScale'))

% ---- Listing 1.9/1.10: Download stock prices
price = csvread('stocks.csv', 1, 0);
y=diff(log(price));
corr(y) % correlation matrix
