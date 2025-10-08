#problem 01
-------------------------

  library(mvtnorm)
library(stats4)
n = 1000
mu = c(11, 8, 12, 19, 10)
sigma = matrix(c(6, 4, 3, 2, 1, 4, 5, 4, 3, 2, 3, 4, 7, 4, 3, 2, 3, 4, 9, 4, 1, 2, 3, 4, 4), nrow = 5)

set.seed(34)
x <- rmvnorm(n, mu, sigma)
mu
sigma
head(x) # ১ম কয়েকটা মান দেখার জন্য

colnames(x) <- paste0("x", 1:5)
par(mfrow = c(1,1))
boxplot(x, col = 2:6, main = "Boxplot of X")

par(mfrow = c(1, 5))
for(i in 1:5) {
  hist(x[, i], col = i+1, breaks = 10,
       probability = T, main = paste0("X", i))
  lines(density(x[,i]), lwd = 2)
}
  
neg.ll=function(mean1,mean2,mean3,mean4,mean5,mean6,
                s11,s22,s33,s44,s55,s66,
                s12,s13,s14,s15,s16,
                s23,s24,s25,s26,
                s34,s35,s36,
                s45,s46,
                s56){
  
  mean=c(mean1,mean2,mean3,mean4,mean5,mean6)
  S=matrix(c(s11,s12,s13,s14,s15,s16,
             s12,s22,s23,s24,s25,s26,
             s13,s23,s33,s34,s35,s36,
             s14,s24,s34,s44,s45,s46,
             s15,s25,s35,s45,s55,s56,
             s16,s26,s36,s46,s56,s66),6,6)
  log.ll=sum(dmvnorm(x,mean,S,log=T))
  return(-log.ll)
}

xbar=colMeans(x)
S=var(x)

mle= mle(minuslogl =neg.ll,
        start = list(mean1=xbar[1],mean2=xbar[2],mean3=xbar[3],mean4=xbar[4],mean5=xbar[5],mean6=xbar[6],
                     s11=S[1,1],s22=S[2,2],s33=S[3,3],s44=S[4,4],s55=S[5,5],s66=S[6,6],
                     s12=S[1,2],s13=S[1,3],s14=S[1,4],s15=S[1,5],s16=S[1,6],
                     s23=S[2,3],s24=S[2,4],s25=S[2,5],s26=S[2,6],
                     s34=S[3,4],s35=S[3,5],s36=S[3,6],
                     s45=S[4,5],s46=S[4,6],
                     s56=S[5,6]))
mle
  
  #problem 02
  -----------------------
  ### a
  rm(list=ls())

library(stats4)
library(mvtnorm)

n = c(500,1500,6000)
mu = c(5, 5)
covmat=matrix(c(8,-3,-3,5),ncol=2)

set.seed(1351)
sample = list(
  rmvnorm(n[1], mu, covmat),
  rmvnorm(n[2], mu, covmat),
  rmvnorm(n[3], mu, covmat)
)
sample # all samples
sample[[1]] # first sample
### b
neg.ll = function(mean1,mean2, s11,s12,s22) {
  mean = c(mean1, mean2)
  S = matrix(c(s11, s12, s12, s22), 2, 2)
  log.ll = sum(dmvnorm(X, mean, S, log = TRUE))
  return(-log.ll)
}
X = sample[[1]]
xbar = colMeans(X)
S = var(X)

mle1 = mle(minuslogl=neg.ll,start=list(mean1=xbar[1],mean2=xbar[2],
                                       s11=S[1,1],s12=S[1,2],s22=S[2,2]))
mle1

X = sample[[2]]
xbar = colMeans(X)
S = var(X)

mle2 = mle(minuslogl=neg.ll,start=list(mean1=xbar[1],mean2=xbar[2],
                                       s11=S[1,1],s12=S[1,2],s22=S[2,2]))
mle2

X = sample[[3]]
xbar = colMeans(X)
S = var(X)

mle3 = mle(minuslogl=neg.ll,start=list(mean1=xbar[1],mean2=xbar[2],
                                       s11=S[1,1],s12=S[1,2],s22=S[2,2]))
mle3
summary(mle3)


par(mfrow=c(1,3))
for(i in 1:3){
  hist(sample[[i]],col=i+1,breaks=10,probability=T,main=paste("Histogram of sample",i))
  lines(density(sample[[i]],lwd=2))
}

library(mvtnorm)
n = c(2000, 5000, 8000)
mu = c(3, 7)

covmat = matrix(c(6, 5, 5, 7), 2)
set.seed(123)

sample = list(
  rmvnorm(n[1], mu, covmat),
  rmvnorm(n[2], mu, covmat),
  rmvnorm(n[3], mu, covmat)
)

par(mfrow = c(1, 3))

X = sample[[1]]
d.2 = c()

for(i in 1:n[1]){
  d.2[i] = t(X[i, ] - mu) %*% solve(covmat) %*% (X[i, ] - mu)
}
hist(d.2, col = 2, xlab = "Mahalanobis Distance")

X = sample[[2]]
d.2 = c()

for(i in 1:n[2]){
  d.2[i] = t(X[i, ] - mu) %*% solve(covmat) %*% (X[i, ] - mu)
}
hist(d.2, col=3, xlab = "Mahalanobis Distance")

X = sample[[3]]
d.2 = c()

for(i in 1:n[3]){
  d.2[i] = t(X[i, ] - mu) %*% solve(covmat) %*% (X[i, ] - mu)
}
hist(d.2, col = 4, xlab = "Mahalanobis Distance")
  
  #problem 03
  ----------------------
  
  y1=c(580,473,664,739,143,127,703,108,185,111,815,770,759,928,849)
y2=c(516,319,369,193,853,632,551,578,074,544,365,522,205,360,137)
y3=c(613,514,782,293,927,512,936,856,244,618,500,542,443,402,396)
y4=c(750,963,107,530,121,8377,118,113,663,816,930,570,789,611,700)
y5=c(185,183,211,189,216,195,215,223,163,190,208,170,197,156,190)
y=data.frame(y1,y2,y3,y4,y5)
# এইটা ২০২৩ এর প্রবলেম সলভ করার জন্য এড করলাম
par(mfrow = c(1, 3))
hist(y1, col = 2, probability = T)
lines(density(y1))

hist(y2, col = 3, probability = T)
lines(density(y2))

hist(y3, col = 4, probability = T)
lines(density(y3))
###
mu0=c(108,500,600,700,180)
y.bar = colMeans(y)
S = var(y)
S.inv = solve(S)

T2 = n*t(y.bar - mu0) %*% S.inv %*% (y.bar - mu0)
T2
n = nrow(y)
p = ncol(y)
F.dist = (n-p)/(p*(n-1)) * T2
F.dist

p.value = pf(F.dist, p, n-p, lower.tail = F)
data.frame(T2, F.dist, p.value, result = ifelse(p.value < 0.05, "H0 reject", "H0 Accept"))

  
  #problem 04
  ---------------------
  library(Hotelling)
n1 = 30
n2 = 50
mu.x = c(7,10,44)
mu.y = c(5,4,2)
sigma.x = matrix(c(0.46,1.18,4.49,1.18,7.40,-1.35,4.49,-1.35,4.24), nrow=3)
sigma.y = matrix(c(0.148,-0.679,0.209,-0.679,4.100,2.200,0.209,2.200,2.1800), nrow=3)

x = list(mean = mu.x, cov = sigma.x, n = n1)
y = list(mean = mu.y, cov = sigma.y, n = n2)
fit = hotelling.test(x, y, var.equal = FALSE)
fit

  
  #problem 05
  -------------------
  
  ### a
  library(mvtnorm)
library(ellipse)
library(jocre)

set.seed(4186)
sigma = matrix(c(5, 2, 2, 5), ncol=2)
mu = c(5, 5)
p = cov2cor(sigma)

X = rmvnorm(100, mu, sigma)
colnames(X) = c("AUC", "Cmax")
plot(X, col = "blue")
lines(ellipse(p, center=mu, level = 0.95), col = "blue")
### b
hotelling = cset(dat = X, method = "hotelling", alpha = 0.1)
summary(hotelling)


  
  #question solve
  ------------------