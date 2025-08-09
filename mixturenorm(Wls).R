rm(list=ls())
set.seed(1218)
library(mvtnorm)

n <- 100
d <- numeric(n)
m <- c(-4,-3,3,4)
a1 <- a2 <- 1/2

for(i in 1:100){
  j <- sample(1:4,1)
  d[i] <- rnorm(1,m[j],0.4)
}

plot(density(d))


iter <- 10^5
mu1_s <- matrix(0,nrow=iter,ncol=3)
mu2_s <- matrix(0,nrow=iter,ncol=3)

mu1_s[1,] <- c(-4,-3,4)
mu2_s[1,] <- c(-3,3,4)


lkh <- function(x){
  s <- 1
  for(i in 1:length(d)){
    pr <- sum(dnorm(d[i],x,0.4))/3
    s <- s*pr
  }
  return(s)
}

prior <- function(x){
  prod(dnorm(x,c(-4,3,4),0.1))
}

inst <- function(x){
  (x[1]>-6 & x[1]<6) * (x[2]>-6 & x[2]<6) * (x[3]>-6 & x[3]<6)
}

for(i in 2:iter){
  
  mu1 <- mu1_s[i-1,]
  mu2 <- mu2_s[i-1,]
  
  # mu1 update
  
  mu1_q <- rmvnorm(1,mean=mu1,sigma=diag(0.1,3))
  
  num <- a1*lkh(mu1_q)*prior(mu1_q)*inst(mu2)+a2*lkh(mu2)*prior(mu2)*inst(mu1_q)
  den <- a1*lkh(mu1)*prior(mu1)*inst(mu2)+a2*lkh(mu2)*prior(mu2)*inst(mu1)
  
  if(den==0){
    mu1 <- mu1
  }
  else{
    prob <- num/den
    if(runif(1)<prob){
      mu1 <- mu1_q
    }
    else{
      mu1 <- mu1
    }
  }

  
  # mu2 update
  mu2_q <- rmvnorm(1,mean=mu2,sigma=diag(0.1,3))
  
  num <- a1*lkh(mu1)*prior(mu1)*inst(mu2_q)+a2*lkh(mu2_q)*prior(mu2_q)*inst(mu1)
  den <- a1*lkh(mu1)*prior(mu1)*inst(mu2)+a2*lkh(mu2)*prior(mu2)*inst(mu1)
  
  if(den==0){
    mu2 <- mu2
  }
  else{
    prob <- num/den
    if(runif(1)<prob){
      mu2 <- mu2_q
    }
    else{
      mu2 <- mu2
    }
  }
  
  mu1_s[i,] <- mu1
  mu2_s[i,] <- mu2
  
  print(i)
  
}

head(mu1_s)
lkh(mu2)

wgt <- function(t1,t2){
  p1 <- a1*lkh(t1)*prior(t1)*inst(t2)
  p2 <- a2*lkh(t2)*prior(t2)*inst(t1)
  
  w1 <- p1/(p1+p2)
  w2 <- p2/(p1+p2)
  
  return(list(w1=w1,w2=w2))
}

m1 <- m2 <- m3 <- numeric(iter)
for(i in 1:iter){
  w <- wgt(mu1_s[i,],mu2_s[i,])
  w_1 <- w$w1
  w_2 <- w$w2
  
  m1[i] <- w_1*mu1_s[i,1]+w_2*mu2_s[i,1]
  m2[i] <- w_1*mu1_s[i,2]+w_2*mu2_s[i,2]
  m3[i] <- w_1*mu1_s[i,3]+w_2*mu2_s[i,3]
  
  print(i)
}

plot(m1,ylim=c(-5,5),type="l")
par(new=T)
plot(m2,ylim=c(-5,5),type="l",col="red")
par(new=T)
plot(m3,ylim=c(-5,5),type="l",col="blue")





