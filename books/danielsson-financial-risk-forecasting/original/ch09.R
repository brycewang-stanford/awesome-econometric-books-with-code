# ---- Listing 9.1/9.2: Hill estimator
ysort = sort(y)                             # sort the returns
CT = 100                                    # set the threshold
iota = 1/mean(log(ysort[1:CT]/ysort[CT+1])) # get the tail index
print(iota)
