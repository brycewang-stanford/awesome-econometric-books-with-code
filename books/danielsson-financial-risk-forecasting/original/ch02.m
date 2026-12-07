% ---- Listing 2.1/2.2: ARCH and GARCH estimation
p = csvread('index.csv', 1, 0);
y=diff(log(p))*100;
y=y-mean(y);
tarch(y,1,0,0);              % ARCH(1)
tarch(y,4,0,0);              % ARCH(4)
tarch(y,4,0,1);              % GARCH(4,1)
tarch(y,1,0,1);              % GARCH(1,1)
tarch(y,1,0,1,'STUDENTST');  % t-GARCH(1,1)

% ---- Listing 2.3/2.4: Advanced ARCH and GARCH estimation
aparch(y,1,1,1);              % APARCH(1,1)
aparch(y,2,2,1);              % APARCH(2,1)
aparch(y,1,1,1,'STUDENTST');  % t-APARCH(1,1)
