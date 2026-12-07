pretty.table <- function (w, wrap.TE = c("(", "", "["), add.sig = c("coef", 
    "TE"), percent = c(0.01, 0.05, 0.1), symbol = c("***", "**", 
    "*", ""), digits = c(3, 3), Rownames=NULL, 
    Colnames=NULL,...) 
{
	w.row <- nrow(w)
	w.col <- ncol(w)
	
	if (w.col%%2!=0)
		stop("Number of columns must be even!")
	
    if (wrap.TE == "(") 
            n <- c("(", ")")
    if (wrap.TE == "") 
            n <- c("", "")
    if (wrap.TE == "[") 
            n <- c("[", "]")
    
    if (length(digits)!=w.col)
    	digits <- rep(x=digits,times=w.col/2)
 
 	for (j in 1:w.col){
    	w[, j] <- round(w[, j], digits[j])
    }
    
    w <- format(w, trim = TRUE, digits = digits, 
    			nsmall = digits, scientific = FALSE)

    out <- matrix(NA, nrow = 2 * w.row, ncol = (w.col/2+1))
    row.sq1 <- seq(from = 1, to = 2 * w.row, by = 2)
    row.sq2 <- seq(from = 2, to = 2 * w.row, by = 2)
    col.sq1 <- seq(from = 1, to = w.col, by = 2)
    col.sq2 <- seq(from = 2, to = w.col, by = 2)
    
    if(is.null(Rownames)){
    out[row.sq1,1] <- rep("",w.row)}else out[row.sq1,1] <- Rownames
    
    out[row.sq2,1] <- ""
    
    for (j in 1:(w.col/2)){
    	out[row.sq1,j+1] <- w[,col.sq1[j]]
    	out[row.sq2,j+1] <- paste(n[1],w[,col.sq2[j]],n[2],sep = "")       
    }
    
    if(is.null(Colnames)){
    		colnames(out) <- rep("",(w.col/2+1))}else colnames(out) <- Colnames
    #rownames(out) <- 1:nrow(out)

    return(out)
}
