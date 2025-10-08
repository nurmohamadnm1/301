###1###


library(mvtnorm)
library(stats4)

n=1800
mu=c(9,13,5,16,10,21)
sigma=matrix(c(4,8,7,5,2,9,8,5,8,6,3,7,7,8,7,2,1,8,5,6,2,1,9,3,2,3,1,9,6,5,9,7,8,3,5,9),nrow=6,byrow=T)
sigma


x=rmvnorm(n,mu,sigma)
head(x)


colnames(x)=paste0("X",1:6)
head(x)

par(mfrow=c(1,1))
boxplot(x,col=3:8,main="the boxplot of X")

par(mfrow=c(1,6))
for(i in 1:6){
  hist(x[,i],col=i+2,breaks=12,probability=T,main=paste0("X",i))
  lines(density(x[,i]),lwd=2)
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

mle=mle(minuslogl =neg.ll,
         start = list(mean1=xbar[1],mean2=xbar[2],mean3=xbar[3],mean4=xbar[4],mean5=xbar[5],mean6=xbar[6],
                      s11=S[1,1],s22=S[2,2],s33=S[3,3],s44=S[4,4],s55=S[5,5],s66=S[6,6],
                      s12=S[1,2],s13=S[1,3],s14=S[1,4],s15=S[1,5],s16=S[1,6],
                      s23=S[2,3],s24=S[2,4],s25=S[2,5],s26=S[2,6],
                      s34=S[3,4],s35=S[3,5],s36=S[3,6],
                      s45=S[4,5],s46=S[4,6],
                      s56=S[5,6]))
mle

########################################################################

###2###
library(mvtnorm)
library(stats4)

n=c(2000,5000,8000)
mu=c(3,7)
sigma=matrix(c(6,5,5,7),ncol=2)

sample=list(
  rmvnorm(n[1],mu,sigma),
  rmvnorm(n[2],mu,sigma),
  rmvnorm(n[3],mu,sigma)
)

sample[[1]]
dim(sample[[1]])


sample[[2]]
dim(sample[[2]])

sample[[3]]
dim(sample[[3]])





neg.ll=function(mean1,mean2,s11,s12,s22){
  mean=c(mean1,mean2)
  S=matrix(c(s11,s12,s12,s22),2,2)
  log.ll=sum(dmvnorm(X,mean,S,log=T))
  return(-log.ll)
}

X=sample[[1]]
x.bar=colMeans(X)
S=var(X)

mle1=mle(minuslogl =neg.ll,start = list(mean1=x.bar[1],mean2=x.bar[2],s11=S[1,1],s12=S[1,2],s22=S[2,2]) )
mle1


X=sample[[2]]
x.bar=colMeans(X)
S=var(X)

mle2=mle(minuslogl =neg.ll,start = list(mean1=x.bar[1],mean2=x.bar[2],s11=S[1,1],s12=S[1,2],s22=S[2,2]) )
mle2

X=sample[[3]]
x.bar=colMeans(X)
S=var(X)

mle3=mle(minuslogl =neg.ll,start = list(mean1=x.bar[1],mean2=x.bar[2],s11=S[1,1],s12=S[1,2],s22=S[2,2]) )
mle3


par(mfrow=c(1,3))
for(i in 1:3){
  hist(sample[[i]],col=i+1,breaks=10,probability=T,main=paste("Histogram of sample",i))
  lines(density(sample[[i]],lwd=2))
}


#####################################################################
###3###


X1=c(119,93,141,124,81,149,95,114,129,103,97,112,82,108,138)
X2=c(257, 208, 163, 191, 202, 167, 153, 207, 243, 238, 162, 178, 224, 222, 240)
X3=c(603, 421, 558, 488, 512, 459, 577, 429, 481, 467, 599, 546, 517, 542, 583)
X4=c(646, 766, 616, 687, 740, 779, 605, 642, 738, 771, 775, 644, 774, 745, 749)
X5=c(796, 943, 830, 825, 916, 835, 814, 799, 882, 957, 790, 893, 948, 860, 979)

x=data.frame(X1,X2,X3,X4,X5)
x

n=nrow(x)
p=ncol(x)

mu0=c(88,290,450,700,860)
xbar=colMeans(x)
S=var(x)
S.inv=solve(S)

T2=n*t(xbar-mu0)%*%S.inv%*%(xbar-mu0)
T2

F.dist=(n-p)*(p*(n-1))*T2
F.dist

p.value=pf(F.dist,p,n-p,lower.tail =F )
p.value

data.frame(T2,F.dist,p.value,result=ifelse(p.value<0.05,"Reject H0","Accept H0"))


###############################################################################3
###4###

library(corpcor)
library(Hotelling)

mat.x=matrix(c(
  57, 102, 173,
  82, 131, 245,
  56, 97, 213,
  77, 126, 163,
  68, 147, 220,
  64, 99, 138,
  58, 123, 159,
  61, 110, 176,
  89, 129, 212,
  40, 106, 200,
  71, 98, 243,
  75, 138, 182,
  86, 119, 246,
  48, 107, 216
),ncol=3,byrow=T)
mat.x

mat.y=matrix(c(51, 93, 197,
               20, 118, 213,
               71, 88, 131,
               17, 103, 174,
               34, 96, 150,
               15, 80, 178,
               45, 98, 166,
               61, 130, 125,
               52, 77, 181,
               23, 112, 177,
               39, 84, 142,
               66, 91, 191,
               74, 121, 183,
               54, 110, 203),ncol=3,byrow=T)
mat.y

n1=nrow(mat.x)
n1
n2=nrow(mat.y)
n1


mean.x=colMeans(mat.x)
mean.x
mean.y=colMeans(mat.y)
mean.y


sigma.x=cov(mat.x)
sigma.x
sigma.y=cov(mat.y)
sigma.y


x=list(mean=mean.x,cov=sigma.x,n=n1)
y=list(mean=mean.y,cov=sigma.x,n=n2)

fit=hotelling.test(x,y,var.equal = F)
fit

#################################################################################
##5##

library(mvtnorm)
library(ellipse)
library(jocre)

n=750
mu=c(5,9)
sigma=matrix(c(3,-4,-4,6),nrow=2)

x=rmvnorm(n,mu,sigma)
x

p=cov2cor(sigma)

plot(x)
lines(ellipse(p,center = mu,level=0.95),col="blue",lwd=2)


hotelling=cset(dat=x,method="hotelling",alpha=0.1)
summary(hotelling)
