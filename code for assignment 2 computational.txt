## Question A ##

# The observed llikelihood is:
# [F(1)-F(0)]^171*[F(2)-F(1)^159*...*[F(15)]^56
# The log-likelihood is:
# [F(1)-F(0)]*171+[F(2)-F(1)*159+...+[F(15)]^56


# Setting F(b)-F(a)
FbFa <- function(a, b, theta){
if(b==Inf){
return(exp(-a*theta)*(theta*(1 + a)+1)/(theta + 1))
}else{
(exp(-a*theta)*(theta*(1+a)+1)-exp(-b*theta)*(theta*(1+b)+1))/(theta+1)
}}

# The log-likelihood function
range <- c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, Inf)
freq <- c(171, 159, 114, 92, 67, 71, 63, 52, 32, 30, 93, 56)

loglike <- function(theta){
l <- 0 # just an initial value
for(i in 1:(length(range)-1)){
prob <- FbFa(range[i],range[i+1],theta) 
# calculate every probability for all intervals
l <- l + freq[i]*log(prob) 
# calculate the log-likelihood
}
return(l)
}

# Calculate the derivatives using (f(x+h)-f(x-h))/(2*h)
h <- 0.001 # h very close to 0

# First derivative
F <- function(theta){
(loglike(theta+h)-loglike(theta-h))/(2*h)
}

# Second derivative
F2nd <- function(theta){
(F(theta+h)-F(theta-h))/(2*h)
}

NR <- function(theta){
i <- 1
histtheta <- theta
t <- 0
while(t==0){
i <- i+1
thetanew <- theta - F(theta)/F2nd(theta)
histtheta <- c(histtheta, thetanew)
if(abs(theta-thetanew)<0.0001) t<-10
theta <- thetanew
}
return(histtheta)
}

results <- NR(0.5)
results # the final value is the MLE 
loglike(0.3409228)

# Grid search just to confirm the estimation
thetas <- seq(0.01, 5, by = 0.001)
vals <- sapply(thetas, loglike)
plot(thetas, vals, type="l", main="Log-Likelihood Function", ylab="l(theta)")
abline(v = 0.341, col = "red")
maximum <- which.max(vals)
maxtheta <- thetas[maximum]
loglike(0.341)
loglike(0.3409228)
# i know there is a problem if i start NR from 0.7 

## Question B ##

# We need to set the integral xfx from a to b

GbGa <- function(a, b, theta){
if(b==Inf){
# >15
(exp(-theta*a)*(theta^2*a*(a+1)+theta*(1+2*a)+2))/(theta*(theta+1))
} else {
(exp(-theta*a)*(theta^2*a*(a+1)+theta*(1+2*a)+2)-exp(-theta*b)*(theta^2*b*(b+1)+theta*(1+2*b)+2))/(theta*(theta+1))
}}

EM <- function(theta){
n <- sum(freq)
i <- 1
histtheta <- theta
t <- 0
while(t==0){
i <- i+1
# For the e step calculate S based on the current theta
s <- 0
for(j in 1:length(freq)){
a <- range[j]
b <- range[j+1]
expvalue <- GbGa(a,b,theta)/FbFa(a,b,theta)
# this is the expected value for each interval
s <- s+freq[j]*expvalue
}
# For the M step solve s*theta^2+(s-n)*theta-2*n=0
# This is a second order equation that can be solved with the determinant
thetanew <- (-(s-n)+sqrt((s-n)^2+8*s*n))/(2*s)
# Choose only the positive formula because theta>0
histtheta <- c(histtheta, thetanew)
if (abs(theta-thetanew)<0.0000001) t<-10
theta <- thetanew
}
return(histtheta)
}

results <- EM(0.5)
tail(results,1) 
# this value maximizes the loglike and its very close to the one from NR
loglike(tail(results,1))


## Question 1 ##

loglikeoptim <- function(theta){
l <- 0 # just an initial value
for(i in 1:(length(range)-1)){
prob <- FbFa(range[i],range[i+1],theta) 
# calculate every probability for all intervals
l <- l + freq[i]*log(prob) 
# calculate the log-likelihood
}
return(-l)
}

optim(par=0.5, loglikeoptim, method="BFGS", hessian=TRUE)
sqrt(1/15784.82) # the standard of the estimation

## Question D ##

# Produce samples from the distribution with parameter theta=0.340921934
# Use composition method to set the distribution
# theta/(theta+1)*Exp(theta)
# 1/(theta+1)*Gamma(2, theta)

th <- 0.340921934
distr <- function(n, theta){
u <- runif(n)
x <- ifelse(u<(theta/(theta+1)), rexp(n, theta), rgamma(n, 2, theta))
return(x)
}


EM2 <- function(theta, freq){
n <- sum(freq)
i <- 1
histtheta <- theta
t <- 0
while(t==0){
i <- i+1
# For the e step calculate S based on the current theta
s <- 0
for(j in 1:length(freq)){
a <- range[j]
b <- range[j+1]
expvalue <- GbGa(a,b,histtheta)/FbFa(a,b,histtheta)
# this is the expected value for each interval
s <- s+freq[j]*expvalue
}
# For the M step solve s*theta^2+(s-n)*theta-2*n=0
# This is a second order equation that can be solved with the determinant
thetanew <- (-(s-n)+sqrt((s-n)^2+8*s*n))/(2*s)
# Choose only the positive formula because theta>0
if (abs(histtheta-thetanew)<0.0000001) t<-10
histtheta <- thetanew
}
return(histtheta)
}


# Run bootstrap sample where we cut each sample from the distribution
# based on the intervals of the exercise
# find the frequencies of the x that are in the intervals
# Calculate the theta of each iteration with EM or NR

res <- NULL
B <- 1000
for(i in 1:B){
x <- distr(1000, th) # produce the samples
# Find the frequencies
boot <- as.vector(table(cut(x, breaks=range, right=FALSE)))
thetastar <- EM2(0.5, boot)
res <- c(res, thetastar)
# res is basically a vector where every element is the thetastar
# for each individual bootstrap
}

sd(res)
# Simple CI
c(th-1.96*sd(res), th+1.96*sd(res))

# Percentile 
quantile(res, c(0.025, 0.975))

# Bias corrected
p0 <- qnorm(mean(res <= th))
p1 <- pnorm(qnorm(0.025) + 2 * b0)
p2 <- pnorm(qnorm(0.975) + 2 * b0)
quantile(res, prob = c(p1, p2))

## Question E ##

# We already have the best theta's for every boot sample we produced
# in the vector res so there isn't any reason to produce again
# a new res. We will calculate P(X>5) for every element of res
# and calculate the quantile CI 
# We basically calculate P(X>5) for the best theta each time

# The probability of X>5
theta5 <- function(theta){
(1+(theta*5)/(theta+1))*exp(-theta*5)
}

# Apply the theta5() to every element of res and find the 85% CI
quantile(sapply(res, theta5), c(0.075, 0.925))

## Question F ##

# In MCEM in the e-step we calculate the expectation through
# the monte carlo estimation (mean), so we don't have the ungrouped
# data of every interval just the frequencies there. We have to 
# find the expectation to be in every interval. If we used the normal 
# distribution we were given to produce a sample we would find the whole
# mean population. So we need to use a truncated form that let's
# us find the the expectation of every interval 

# Set the truncated distribution
# If X follows our distribution (g(x)), the truncated distribution
# in an interval [a,b] is equal to g(x)/(F(b)-F(a))

truncsample <- function(M, a, b, theta) {
res <- c()
# For >15 we set a limit because otherwise we will have problems
blim <- if(b == Inf) a + 20 else b  
while(length(res) < M) {
# We produce enough values 5*M
cand <- distr(M * 5, theta) 
# Keep those that are in the interval every time     
keep <- cand[cand >= a & cand <= blim]
res <- c(res, keep)
}
return(res[1:M])
}

set.seed(512)

MCEM <- function(theta, freq){
n <- sum(freq)
M <- 500
histtheta <- theta
t <- 0
while(t==0){
# For the e step calculate S based on the current theta
s <- 0
# Produce a sample for j times which is the number of our frequencies
# 
for(j in 1:length(freq)){
a <- range[j]
b <- range[j+1]
# Produce a sample with 500 values every time
y <- truncsample(M, a, b, histtheta) 
# Estep: expectation with monte carlo
expvalue <- mean(y) 
# Expected value: the frequencies we had in the original sample*the simulated values
s <- s+freq[j]*expvalue
}
# For the M step solve s*theta^2+(s-n)*theta-2*n=0
# This is a second order equation that can be solved with the determinant
thetanew <- (-(s-n)+sqrt((s-n)^2+8*s*n))/(2*s)
# Choose only the positive formula because theta>0
if (abs(histtheta-thetanew)<0.00001) t<-10
histtheta <- thetanew
}
return(histtheta)
}

MCEM(0.5, freq=freq)
loglike(0.3405835)



