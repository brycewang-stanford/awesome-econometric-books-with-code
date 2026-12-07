% ---- Listing 0.1: Entering and Printing Data
x = 10;             % assign x the value 10, silencing output print with ;
disp(x)             % display x

% ---- Listing 0.2: Vectors, Matrices and Sequences
y = [1,3,5,7,9]            % lists are denoted by square brackets
y(3)                       % calling 3rd element (MATLAB indices start at 1)
size(y)                    % shows that y is 1 x 5 (a row vector, by default)
length(y)                  % as expected, y has length 5
v = nan(2,3)               % fill a 2 x 3 matrix with NaN values
size(v)                    % as expected, v is size (2,3)
w = repmat([1,2,3]', 2, 3) % repeats matrix twice by rows, thrice by columns
s = 1:10                   % s is a list of integers from 1 to 10 inclusive

% ---- Listing 0.3: Basic Summary Statistics
y = [3.14; 15; 9.26; 5];    % List with semicolons is a column vector
sum(y)         % sum of all elements of y
prod(y)        % product of all elements of y
max(y)         % maximum value of y
min(y)         % minimum value of y
range(y)       % difference between max and min value of y
mean(y)        % arithmetic mean
median(y)      % median
var(y)         % variance
cov(y)         % covar matrix = variance for single vector
corrcoef(y)    % corr matrix = [1] for single vector
sort(y)        % sorting in ascending order
log(y)         % natural log

% ---- Listing 0.4: Calculating Moments
mean(y)      % mean
var(y)       % variance
std(y)       % unbiased standard deviation, by default
skewness(y)  % skewness
kurtosis(y)  % kurtosis

% ---- Listing 0.5: Basic Matrix Operations
z = [1, 2; 3, 4]  % z is a 2 x 2 matrix (Note the use of ; as row separator)
x = [1, 2]        % x is a 1 x 2 matrix
z * x'            % this evaluates to a 2 x 1 matrix
vertcat(z,x)      % "stacking" z and x vertically
horzcat(z,x')     % "stacking z and x' horizontally

% ---- Listing 0.6: Statistical Distributions
q = -3:1:3                       % specify a set of values
p = 0.1:0.1:0.9                  % specify a set of probabilities
norminv(p, 0, 1)                 % element-wise inverse Normal quantile
tcdf(q, 4)                       % element-wise cdf under Student-t(4)
chi2pdf(q, 2)                    % element-wise pdf under Chisq(2)
x = trnd(5, 100, 1);             % Sampling 100 times from t dist with 5 df
y = normrnd(0, 1, 100, 1);       % Sampling 50 times from a standard normal 
res = fitdist(x, "Normal")       % Fitting x to normal dist

% ---- Listing 0.7: Statistical Tests
x = trnd(5, 500, 1);                    % Create hypothetical dataset x
[h1, p1, jbstat] = jbtest(x)            % Jarque-Bera test for normality
[h2, p2, lbstat] = lbqtest(x,'lags',20) % Ljung-Box test for serial correlation - Needs Econometrics Toolbox

% ---- Listing 0.8: Time Series
x = trnd(5, 60, 1); % Create hypothetical dataset x
subplot(1,2,1)
autocorr(x, 20)     % autocorrelation for lags 1:20
subplot(1,2,2)
parcorr(x,20)       % partial autocorrelation for lags 1:20

% ---- Listing 0.9: Loops and Functions
for i = 3:7        % iterates through [3,4,5,6,7]
    i^2  
end
X = 10;
if (rem(X,3) == 0)
    disp("X is a multiple of 3")
else 
    disp("X is not a multiple of 3")
end

% ---- Listing 0.10: Basic Graphs
y = normrnd(0, 1, 50, 1);
z = trnd(4, 50, 1);
subplot(2,2,1)
bar(y)            % bar plot
title("Bar plot")
subplot(2,2,2)
plot(y)           % line plot
title("Line plot")
subplot(2,2,3)
histogram(y)      % histogram
title("Histogram")
subplot(2,2,4)
scatter(y,z)      % scatter plot
title("Scatter plot")

% ---- Listing 0.11: Miscellaneous Useful Functions
x = 8.0;
isfloat(x)
x = int8(x);
isinteger(x)
