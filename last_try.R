rm(list=ls())
set.seed(1227)
library(mvtnorm)

n <- 100
d <- numeric(n)
m <- c(-4,-3,3,4)
a1 <- a2 <- 1/2
sig <- 0.4
p <- c(1/3,1/3,1/3)

for(i in 1:100){
  j <- sample(1:4,1)
  d[i] <- rnorm(1,m[j],sig)
}

plot(density(d))


lkh <- function(mu,z){
  mu_vec <- mu[z]
  return(exp(-sum((d-mu_vec)^2)/2*sig^2))
}

prior <- function(mu){
  dmvnorm(mu,mean=c(-0,0,0),sigma=diag(1,3))
}

z_prob <- function(mu,x){
  
  den <- (dnorm(x,mu[1],0.4)+dnorm(x,mu[2],0.4)+dnorm(x,mu[3],0.4))/3
  prob1 <- dnorm(x,mu[1],0.4)/(3*den)
  prob2 <- dnorm(x,mu[2],0.4)/(3*den)
  prob3 <- dnorm(x,mu[3],0.4)/(3*den)
  
  return(list(p1=prob1,p2=prob2,p3=prob3))
}


iter <- 10^5
mc_mu1 <- mc_mu2 <- matrix(0,nrow=iter,ncol=3)
mc_z1 <- mc_z2 <- matrix(0,nrow=iter,ncol=100)
mc_mu1[1,] <- rmvnorm(1,mean=c(0,0,0),sigma=diag(0.1,3))
mc_mu2[1,] <- rmvnorm(1,mean=c(0,0,0),sigma=diag(0.1,3))


for(j in 2:iter){
  mu1 <- mc_mu1[j-1,]
  mu2 <- mc_mu2[j-1,]
  z1 <- z2 <- numeric(100)

  # z1 & z2 update
  for(i in 1:100){
    z1[i] <- sample(1:3,1,prob=c(z_prob(mu1,d[i])$p1,z_prob(mu1,d[i])$p2,z_prob(mu1,d[i])$p3))
    z2[i] <- sample(1:3,1,prob=c(z_prob(mu2,d[i])$p1,z_prob(mu2,d[i])$p2,z_prob(mu2,d[i])$p3))
    }
  
  
  # mu1 update
  mu1_q <- rmvnorm(1,mu1,sigma = diag(0.1,3))
  if(prod(mu1_q<6 & mu1_q>-6)==1){
    num <- a1*lkh(mu1_q,z1)*prior(mu1_q)+a2*lkh(mu2,z2)*prior(mu2)
    den <- a1*lkh(mu1,z1)*prior(mu1)+a2*lkh(mu2,z2)*prior(mu2)
    
    prob <- num/den
    if(runif(1)<prob){
      mu1 <- mu1_q
    }
    else{
      mu1 <- mu1
    }
  }
  else{
    mu1 <- mu1
  }
  
  # mu2 update
  mu2_q <- rmvnorm(1,mu2,sigma = diag(0.1,3))
  if(prod(mu2_q<6 & mu2_q>-6)==1){
    num <- a1*lkh(mu1,z1)*prior(mu1)+a2*lkh(mu2_q,z2)*prior(mu2_q)
    den <- a1*lkh(mu1,z1)*prior(mu1)+a2*lkh(mu2,z2)*prior(mu2)
    
    prob <- num/den
    if(runif(1)<prob){
      mu2 <- mu2_q
    }
    else{
      mu2 <- mu2
    }
  }
  else{
    mu2 <- mu2
  }
  
  mc_mu1[j,] <- mu1
  mc_mu2[j,] <- mu2
  mc_z1[j,] <- z1
  mc_z2[j,] <- z2
  print(j)

}

wgt <- function(m1,m2,z1,z2){
  
  p1 <- a1*lkh(m1,z1)*prior(m1)
  p2 <- a2*lkh(m2,z2)*prior(m2)
  
  w1 <- p1/(p1+p2)
  w2 <- p2/(p1+p2)
  
  return(list(w1=w1,w2=w2))
  
}

mu_est <- matrix(0,nrow=iter,ncol=3)
for(i in 1:iter){
  ww <- wgt(mc_mu1[i,],mc_mu2[i,],mc_z1[i,],mc_z2[i,])
  w1 <- ww$w1
  w2 <- ww$w2
  mu_est[i,1] <- w1*mc_mu1[i,1]+w2*mc_mu2[i,1]
  mu_est[i,2] <- w1*mc_mu1[i,2]+w2*mc_mu2[i,2]
  mu_est[i,3] <- w1*mc_mu1[i,3]+w2*mc_mu2[i,3]
  print(i)
}

plot(mu_est[,1],ylim = c(-5,5),type="l",ylab="",col="yellow")
par(new=T)
plot(mu_est[,2],ylim = c(-5,5),type="l",ylab="",col="green")
par(new=T)
plot(mu_est[,3],ylim = c(-5,5),type="l",ylab="",col="blue",main="prior sd=1")


plot(mc_mu1[,1],ylim = c(-6,6),type="l",ylab="")
par(new=T)
plot(mc_mu1[,2],ylim = c(-6,6),type="l",ylab="",col="red")
par(new=T)
plot(mc_mu1[,3],ylim = c(-6,6),type="l",ylab="",col="blue")


plot(mc_mu2[,1],ylim = c(-6,6),type="l",ylab="")
par(new=T)
plot(mc_mu2[,2],ylim = c(-6,6),type="l",ylab="",col="red")
par(new=T)
plot(mc_mu2[,3],ylim = c(-6,6),type="l",ylab="",col="blue")





