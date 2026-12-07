# ---- 3.1 Matrices and Vectors
matA = matrix(data=c(1,2,3,4,5,6),nrow=2,ncol=3,byrow=TRUE)
matA

# ---- 3.1 Matrices and Vectors
class(matA)

# ---- 3.1 Matrices and Vectors
matrix(data=c(1,2,3,4,5,6),nrow=2,ncol=3)

# ---- 3.1 Matrices and Vectors
dim(matA)

# ---- 3.1 Matrices and Vectors
dimnames(matA) = list(c("row1","row2"),c("col1","col2","col3"))
matA

# ---- 3.1 Matrices and Vectors
colnames(matA) = c("col1", "col2", "col3")
rownames(matA) = c("row1", "row2")
matA

# ---- 3.1 Matrices and Vectors
matA[1, 2]

# ---- 3.1 Matrices and Vectors
matA["row1", "col1"]

# ---- 3.1 Matrices and Vectors
matA[1, ]

# ---- 3.1 Matrices and Vectors
matA[, 2]

# ---- 3.1 Matrices and Vectors
matA[1, , drop=FALSE]

# ---- 3.1 Matrices and Vectors
matA[, 2, drop=FALSE]

# ---- 3.1 Matrices and Vectors
xvec = c(1,2,3)
xvec

# ---- 3.1 Matrices and Vectors
xvec = 1:3
xvec

# ---- 3.1 Matrices and Vectors
xvec = seq(from=1,to=3,by=1)
xvec

# ---- 3.1 Matrices and Vectors
class(xvec)

# ---- 3.1 Matrices and Vectors
dim(xvec)

# ---- 3.1 Matrices and Vectors
names(xvec) = c("x1", "x2", "x3")
xvec

# ---- 3.1 Matrices and Vectors
as.matrix(xvec)

# ---- 3.1 Matrices and Vectors
matA = matrix(data=c(1,2,3,4,5,6),nrow=2,ncol=3,byrow=TRUE)
matA

# ---- 3.1 Matrices and Vectors
t(matA)

# ---- 3.1 Matrices and Vectors
xvec = c(1,2,3)
t(xvec)

# ---- 3.2.1 Addition and subtraction
matA = matrix(c(4,9,2,1),2,2,byrow=TRUE)
matB = matrix(c(2,0,0,7),2,2,byrow=TRUE)
matA

# ---- 3.2.1 Addition and subtraction
matB

# ---- 3.2.1 Addition and subtraction
# matrix addition
matC = matA + matB
matC

# ---- 3.2.1 Addition and subtraction
# matrix subtraction
matD = matA - matB
matD

# ---- 3.2.2 Scalar multiplication
matA = matrix(c(3,-1,0,5),2,2,byrow=TRUE)
matC = 2*matA
matC

# ---- 3.2.3 Matrix multiplication
matA = matrix(1:4,2,2,byrow=TRUE)
matB = matrix(c(1,2,1,3,4,2),2,3,byrow=TRUE)
matA

# ---- 3.2.3 Matrix multiplication
matB

# ---- 3.2.3 Matrix multiplication
dim(matA)

# ---- 3.2.3 Matrix multiplication
dim(matB)

# ---- 3.2.3 Matrix multiplication
matC = matA%*%matB
matC

# ---- 3.2.3 Matrix multiplication
matA = matrix(c(1,2,3,4), 2, 2, byrow=TRUE)
vecB = c(2,6)
matA%*%vecB

# ---- 3.2.3 Matrix multiplication
vecX = c(1,2,3)
vecY = c(4,5,6)
t(vecX)%*%vecY

# ---- 3.2.3 Matrix multiplication
crossprod(vecX, vecY)

# ---- 3.2.4 The identity matrix
matI = diag(2)
matI

# ---- 3.2.4 The identity matrix
matA = matrix(c(1,2,3,4), 2, 2, byrow=TRUE)
matI%*%matA

# ---- 3.2.4 The identity matrix
matA%*%matI

# ---- 3.2.5 Diagonal, lower triangular and upper triangular matrices
matD = diag(1:3)
matD

# ---- 3.2.5 Diagonal, lower triangular and upper triangular matrices
matA = matrix(c(1,2,3,4,5,6,7,8,9), 3, 3)
matA

# ---- 3.2.5 Diagonal, lower triangular and upper triangular matrices
lower.tri(matA)

# ---- 3.2.5 Diagonal, lower triangular and upper triangular matrices
upper.tri(matA)

# ---- 3.2.5 Diagonal, lower triangular and upper triangular matrices
matA[lower.tri(matA)]

# ---- 3.2.5 Diagonal, lower triangular and upper triangular matrices
matA[upper.tri(matA)]

# ---- 3.3 Representing Summation Using Matrix Notation
# create vector of 1's and a vector of x
onevec = rep(1,3)
onevec

# ---- 3.3 Representing Summation Using Matrix Notation
xvec = c(1,2,3)
# sum elements in x
t(xvec)%*%onevec

# ---- 3.3 Representing Summation Using Matrix Notation
crossprod(xvec,onevec)

# ---- 3.3 Representing Summation Using Matrix Notation
sum(xvec)

# ---- 3.3 Representing Summation Using Matrix Notation
crossprod(xvec)

# ---- 3.3 Representing Summation Using Matrix Notation
sum(xvec^2)

# ---- 3.3 Representing Summation Using Matrix Notation
yvec = 4:6
xvec

# ---- 3.3 Representing Summation Using Matrix Notation
yvec

# ---- 3.3 Representing Summation Using Matrix Notation
crossprod(xvec,yvec)

# ---- 3.3 Representing Summation Using Matrix Notation
crossprod(yvec,xvec)

# ---- 3.4 Systems of Linear Equations
matA = matrix(c(1,1,2,-1), 2, 2, byrow=TRUE)
vecB = c(1,1)

# ---- 3.4 Systems of Linear Equations
matA.inv = solve(matA)
matA.inv

# ---- 3.4 Systems of Linear Equations
matA.inv%*%matA

# ---- 3.4 Systems of Linear Equations
matA%*%matA.inv

# ---- 3.4 Systems of Linear Equations
z = matA.inv%*%vecB
z

# ---- 3.4.1 Rank of a matrix
library(Matrix)
Amat = matrix(c(1,3,5,2,4,6), 2, 3, byrow=TRUE)
as.numeric(rankMatrix(Amat))

# ---- 3.4.2 Partitioned matrices and partitioned inverses
A11mat = matrix(c(1,2,5,6), 2, 2, byrow=TRUE) 
A12mat = matrix(c(3,4,7,8), 2, 2, byrow=TRUE) 
A21mat = matrix(c(9,10,13,14), 2, 2, byrow=TRUE) 
A22mat = matrix(c(11,12,15,16), 2, 2, byrow=TRUE) 
Amat = rbind(cbind(A11mat, A12mat), cbind(A21mat, A22mat)) 
Amat

# ---- 3.5.1 Matrix square root
Rho = matrix(c(1, 0.75, 0.75, 1), 2, 2)
Rho

# ---- 3.5.1 Matrix square root
C = chol(Rho)
C

# ---- 3.5.1 Matrix square root
t(C)%*%C

# ---- 3.5.1 Matrix square root
Rho = matrix(c(1, 1, 1, 1), 2, 2)
Rho

# ---- 3.5.1 Matrix square root
chol(Rho, pivot=TRUE)

# ---- 3.6.3 Correlation matrix
sigma.1 = 1
sigma.2 = 2
rho.12 = 0.5
sigma.12 = rho.12*sigma.1*sigma.2
Sigma = matrix(c(sigma.1^2, sigma.12, sigma.12, sigma.2^2), 
               2, 2, byrow=TRUE)
Sigma

# ---- 3.6.3 Correlation matrix
cov2cor(Sigma)

# ---- 3.6.7 Multivariate normal distribution
mu.vec = c(1,1)
sigma.1 = 1
sigma.2 = 2
rho.12 = 0.5
sigma.12 = rho.12*sigma.1*sigma.2
Sigma = matrix(c(sigma.1^2, sigma.12, sigma.12, sigma.2^2), 
               2, 2, byrow=TRUE)
mu.vec

# ---- 3.6.7 Multivariate normal distribution
Sigma

# ---- 3.6.7 Multivariate normal distribution
Sigma.5 = chol(Sigma)
Sigma.5

# ---- 3.6.7 Multivariate normal distribution
n = 2
set.seed(123)
Z = rnorm(n)

# ---- 3.6.7 Multivariate normal distribution
X = mu.vec + t(Sigma.5)%*%Z
X

# ---- 3.11 Solutions to Selected Problems
matA = matrix(c(1,4,7,2,4,8,6,1,3), 3, 3, byrow=T)
matA

# ---- 3.11 Solutions to Selected Problems
matB = matrix(c(4,4,0,5,9,1,2,2,5), 3, 3, byrow=T)
matB

# ---- 3.11 Solutions to Selected Problems
vecx = matrix(c(1,2,3), 3, 1)
vecx

# ---- 3.11 Solutions to Selected Problems
vecy = matrix(c(5,2,7), 3, 1)
vecy

# ---- 3.11 Solutions to Selected Problems
t(matA)

# ---- 3.11 Solutions to Selected Problems
t(matB)

# ---- 3.11 Solutions to Selected Problems
t(vecx)

# ---- 3.11 Solutions to Selected Problems
t(vecy)

# ---- 3.11 Solutions to Selected Problems
matA + matB

# ---- 3.11 Solutions to Selected Problems
matA - matB

# ---- 3.11 Solutions to Selected Problems
2*matA

# ---- 3.11 Solutions to Selected Problems
matA%*%vecx

# ---- 3.11 Solutions to Selected Problems
t(vecy)%*%matA%*%vecx

# ---- 3.11 Solutions to Selected Problems
x.vals = seq(-1, 2, length = 20)
y.vals = 1 - x.vals
plot(x.vals, y.vals, type="l", col="blue", lwd=2)
abline(a=0.5,b=-0.5, lwd=2)
abline(v=1)
abline(h=0)

# ---- 3.11 Solutions to Selected Problems
matA = matrix(c(1,1,2,4), 2, 2, byrow=T)
matA

# ---- 3.11 Solutions to Selected Problems
vecb = matrix(c(1,2), 2, 1)
vecb

# ---- 3.11 Solutions to Selected Problems
matA.inv = solve(matA)
z = matA.inv%*%vecb
z

# ---- 3.11 Solutions to Selected Problems
vecmu = matrix(c(0.01,0.04,0.02), 3, 1)
matSigma = matrix(c(0.1,0.3,0.1,0.3,0.15,-0.2,0.10,-0.20, 0.08), 3, 3, byrow=T)
vecx = matrix(c(1/3,1/3,1/3), 3, 1)

# ---- 3.11 Solutions to Selected Problems
crossprod(vecmu, vecx)

# ---- 3.11 Solutions to Selected Problems
t(vecx)%*%matSigma%*%vecx
