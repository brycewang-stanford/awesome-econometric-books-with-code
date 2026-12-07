# ---- Listing 3.1/3.2: Download stock prices
using CSV, Statistics, DataFrames;
p = CSV.read("stocks.csv", DataFrame);
y1 = diff(log.(p[:,1])).*100; # consider first two stocks
y2 = diff(log.(p[:,2])).*100; # convert prices to returns
y1 = y1 .- mean(y1); # subtract mean
y2 = y2 .- mean(y2);
y = hcat(y1,y2);                  # combine both series horizontally
T = size(y,1);                    # get the length of time series

# ---- Listing 3.3/3.4: EWMA
EWMA = fill(NaN, (T,3))
lambda = 0.94
S = cov(y)                                        # initial (t=1) covar matrix
EWMA[1,:] = [S[1], S[4], S[2]]                    # extract var and covar
for i in 2:T                                      # loop though the sample
    S = lambda*S + (1-lambda)*y[i-1,:]*(y[i-1,:])'
    EWMA[i,:] = [S[1], S[4], S[2]]                # convert matrix to vector
end
EWMArho = EWMA[:,3]./sqrt.(EWMA[:,1].*EWMA[:,2]);  # calculate correlations

# ---- Listing 3.5/3.6: OGARCH


# ---- Listing 3.7/3.8: DCC
using ARCHModels, Plots;
dcc = fit(DCC{1, 1, GARCH{1, 1}}, y; meanspec = NoIntercept);
H = covariances(dcc);
DCCrho = [correlations(dcc)[i][1,2] for i = 1:T];
plot(DCCrho, title = "Correlations", legend = false)

# ---- Listing 3.9/3.10: Correlation comparison

