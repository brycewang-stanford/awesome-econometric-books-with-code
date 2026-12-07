##/*-------------------------------------------------------------------------*/
#/*       BBBBBBBBBB      UUU      UUU   MMM       MMM   PPPPPPPPPP         */
#/*       BBB    BBBB     UUU      UUU   MMMM     MMMM   PPP     PPP        */
#/*       BBB     BBBB    UUU      UUU   MMMM     MMMM   PPP      PPP       */
#/*       BBB    BBBB     UUU      UUU   MMMMM   MMMMM   PPP     PPP        */
#/*       BBBBBBBBBB      UUU      UUU   MMMMMMMMMMMMM   PPPPPPPPPP         */
#/*       BBB    BBBB     UUU      UUU   MMM  MMM  MMM   PPP                */
#/*       BBB     BBBB    UUU      UUU   MMM   M   MMM   PPP                */
#/*       BBB    BBBB      UUU    UUU    MMM       MMM   PPP                */
#/*       BBBBBBBBB          UUUUUU      MMM       MMM   PPP                */
#/*-------------------------------------------------------------------------*/
#
#/*Code to Perform Silverman's Kernel Test(Allows for recalibration following Hall and York 2001)*/
#/*Started 08/23/04-----------------Revised 11/21/06                                             */
#/*Please note that if you have a density that is u-shpaed and there isn't enough data in        */
#/*the tails to distinguish modes then the code will not perform well                            */

# 
# Translated from Christopher Parmeter's GAUSS Code
# 
# input: `xt', the matrix of data (n x k)
# n is the number of observations
# k is the number of densities to test
# ww is the column of weights (optional for weighted Silverman test)
# 
# other inputs to functions are explained along the code
# 

# -------------------------------------------------------
# ---------------------Functions-------------------------
# -------------------------------------------------------

# Density Estimate
# 
denest = function(h, wayt, xvar, range){
    ipi    = 1 / ( sqrt( 2 * pi ) );
    dens = 0;
    for(j in 1:length(range) ){
        z    = (range[j] - xvar) / h;
        kelx = wayt * exp(-0.5*(z^2)) * ipi;
        kelx = sum(kelx) / (length(xvar)*h);
        dens = c(dens,kelx);
    }
    # 
    dens = dens[2:length(dens)];
    return(dens);
}

# Calculate the number of modes

mode = function(dens, kzero){

	p = 2; ## currently rigged to only look at uni vs. multimodality

    # 
    # Determine the values of the kernel that are above the tail cutoff
    # 
    above = ifelse(dens >= kzero, 1, 0);
    above = c(above,0);        # The last point will not represent a mode
    # 
    # Here we shift dens up by one and down by one to determine slope changes
    # 
    denslow  = c(0,dens);
    denshigh = c(dens,0);
    change   = denshigh - denslow; # or just change = diff(dens)
    # 
    # Here we determine which parts of the kernel are increasing and decreasing
    # 
    dec_inc = ifelse(change > 0, 1, 0);   # 1 for increasing, 0 for decreasing
    count   = rep(0,length(dec_inc));
    # 
    for(j in 1:(length(count) - p) ){
        nextp = sum(dec_inc[j:(j+p)]);
        if(nextp > 1){    
            count[j] = 1;
        }
    }
    # 
    # Here we determine how many modes we have
    # 
    dec_inc = dec_inc[count == 0];
    above   = above[count == 0];
    dec_inc = dec_inc * above;
    numbmod = sum(dec_inc);  # This is the number of modes
    # 
    return(numbmod);
}

# -------------------------------------------------------
# -------------------End Functions-----------------------
# -------------------------------------------------------
                

bump = function(xt, alpha = 0.05, d = 1000, b = 999, mm = 2, g = 512, c = 1, p = 2, pval = 1,
                t = 0, w = 0, ww = 0, up1 = 4, up2 = .2, tol = 1.5){
    cat("\n")
    # g = number of kernel evaluation points;
    # d = increment to decrease bandwidth while searching
    #   The larger down is the longer the code will run;
    # c = indicator whether to perform normal silverman or recalibrated test;
    #   c = 1 will calibrate testing procedure;
    # mm = # of modes interested in graphing and testing against;
    #   If using the Calibrated Test then Maxmode == 2 
    # p = persistence towards finding a mode
    #   p should be no lower than 2 for robust results
    # alpha = signifigance level for calibrated method
    # pval = indicator whether to perform signifigance testing
    #   pval = 1 will perform bandwidth testing
    # b = # of bootstrap replications when pval = 1
    # t = Transform the data:: 1 mean; 2 sum; 3 logarithmic
    # w = 1 will run weighted silverman test
    # ww is the vector of weights
    # up1  will enlarge from above the interval over which to search for h, 
    # up2 will enlarge from below
    # tol is the tolerance to modes created by the tail points, the bigger it is the less tolerance
    #   Cheng and Hall recommend 1.5
    
    xt = as.matrix(xt); if(nrow(xt) == 1){ xt = t(xt) }
    n = nrow(xt);
    k = ncol(xt);    
    
    # Creating the calibration number for the significance level
    # See Hall and York 2001, pg. 524
    if(c == 1){        
        a1 =   .94029;
        a2 = -1.59914;
        a3 =   .17695;
        a4 =   .48971;
        a5 = -1.77793;
        a6 =   .36162;
        a7 =   .42423;
        lambda = (a1*alpha^3 + a2*alpha^2 + a3*alpha + a4) / 
                 (alpha^3 + a5*alpha^2 + a6*alpha + a7);
    } else{
        lambda = 1;
        }
    
    # Weights
    
    if(w == 1){
        k = ncol(xt) - 1;
        weight  = ww / sum(ww);
        number  = 1 / min(weight);
        num1    = ceiling(number * weight); 
    
        wxvar   = matrix(0, nrow = sum(num1), ncol = ncol(xt) - ww );
    
        c2 = 1;
    
        for(c1 in 1:n){
    
            for(c3 in 1:num1[c1]){
                    
                wxvar[c2,.] = xt[c1,(ww+1):ncol(xt)];
    
                c2 = c2 + 1;
                
            }
                    
        }
    
        nex     = sumc(num1);   
        
    } else{
    
        weight = matrix(1, nrow = n, ncol = 1);
        wxvar  = xt[,(ww+1):k]; wxvar = as.matrix(wxvar); if(nrow(wxvar) == 1){ wxvar = t(wxvar) }
        nex    = n;            
    
        }
        
    # -----------------------------------------------------------------
    # ---------------Start the Loop for Multiple Tests-----------------
    # -----------------------------------------------------------------
    
    p.values = matrix(nrow = k, ncol = 3)
            
    for(jj in (ww + 1):k){
        cat("=============================================================","\n")
        cat("\n")
        cat("   density ",jj,"\n")
        cat("\n")
        
        x = sort(xt[,jj]);
        wx = sort(wxvar[,(jj-ww)]);
    
        if(t == 1){ x = x / mean(x); wx = wx / mean(wx); }
        if(t == 2){ x = x / sum(x); wx = wx / sum(wx); }
        if(t == 3){ x = x / log(x); wx = wx / log(wx); }
    
        # Specifying the data vector to evaluate modes
    
        ipi    = 1 / ( sqrt( 2 * pi ) );
        xrange = x[n] - x[1];
        adj    = xrange / g;
        l_h    = seq(x[1], x[n], adj);
    
        # Find variance and optimal bandwidth of data
    
        oph      = 1.06 * sd(x) * (n^(-.2));
        hu       = up1 * oph;
        hl       = up2 * oph;
        inc      = (hu - hl) / d;
        hs       = seq(hu, hl, -inc);                          
        numbmode = rep(0,length(hs));
        bandwith = rep(0,length(hs));
    
        # -------------------------------------------------------
        # -------------------Start Silverman Test----------------
        # Starting the loop to determine the critical bandwidths 
        # -------------------------------------------------------
    
        for(j in 1:length(hs) ){
            
            # Create kernel estimate
            
            h     = hs[j];
            dens  = denest(h, weight, x, l_h);
            kzero = tol * ipi / n / h ;
            
            # Determine the number of modes for the density
            
            numbmod = mode(dens, kzero);            
    
            # Store Values
    
            numbmode[j] = numbmod;
            bandwith[j] = h;    
    
        }
    
        # Determine the optimal bandwidths for each mode
    
        band0 = ifelse(bandwith == 0, 1, 0);
        mode0 = ifelse(numbmode == 0, 1, 0);
    
        bandwith = bandwith[band0 == 0];
        numbmode = numbmode[band0 == 0];
    
        crit   = numbmode[1:(length(numbmode)-1)] - numbmode[2:length(numbmode)];
        select = c(ifelse(crit < 0, 1, 0),0);
    
        hcrit  = bandwith[select == 1];
        numod  = numbmode[select == 1];
    
        # Display number of modes along with critical bandwidths

        cat("\n")
        cat("   Number of Modes along with Critical Bandwidths \n")
    
        hcrit_numod = as.matrix(cbind(hcrit,numod))
        colnames(hcrit_numod) = c("Critical Bandwidth","  Number of Modes")

        cat("\n")

        print(hcrit_numod)

        cat("\n\n")
    
        # -------------------------------------------------------
        # ----------------Bootstrap Section----------------------
        # -------------------------------------------------------
    
        if(pval == 1){
    
            for(j in 1:(mm - 1) ){
    
                numbmod = rep(0,b)
    
                for(i in 1:b){
                
                    # to have results (p-value) that are replicable, use `seed'
                    # otherwise comment it out
                    
                    seed = 14 + 23 * i + 5 * jj + 2 * j; 
                    set.seed(seed);
                    
                    qvar   = sample(wx, n, replace = T);
                    
                    # cindex = ceiling(runif(n) * nex);
                    # qvar   = wx[cindex];
                    e      = rnorm(n);
            
                    # Initialize the Transformation of the Data
                    
                    qvar = mean(qvar) + 1 / (sqrt(1 + (hcrit[j]^2) / var(x) ) ) * 
                           (qvar - mean(qvar) + hcrit[j] * e);
                    qvar = sort(qvar);
    
                    if(c == 1 & j == 1){
    
                        h = hcrit[j] * lambda;
    
                    } else{
    
                        h = hcrit[j];
    
                    }
    
                    qrange  = qvar[n] - qvar[1];
                    adj     = qrange / g;
                    ql_h    = seq(qvar[1], qvar[n], adj);
                    samp    = denest(h, rep(1,n), qvar, ql_h);
                    kzeros  = tol * ipi / n / h;
                    
                    numbmod[i] = mode(samp, kzeros);
    
                }
    
                pvalue = sum(numbmod > j) / b
    
                h_j_pvalue = as.matrix(cbind(h,j,pvalue))
                colnames(h_j_pvalue) = 
                c("Critical Bandwidth","  Number of Modes", "  Alpha Level Test")

                cat("   p-value that density has ",j," modes \n")
                cat("\n")

                print(h_j_pvalue)

                cat("\n\n")
                
                p.values[jj,] = cbind(h,j,pvalue)
                    
                cat("=============================================================","\n\n")
                                
            }
    
        }
        
        # -------------------------------------------------------
        # --------------End Bootstrap Section--------------------
        # -------------------------------------------------------
    }
    
    rezultz = list(p.values = p.values)
    return(rezultz)
}

#time1 = proc.time()
# 
# bump(y_b, b = 5000);bump(y_c, b = 5000)
# 
#time2 = proc.time()
#time = (time2-time1)/60
#cat("\n\n","   Time elapsed is", time[1], "minutes","\n\n")
 
