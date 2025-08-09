rm(list=ls())
library(DirichletReg)
library(mvtnorm)

## data ##
set.seed(1224)
n <- 100
d <- numeric(n)
m <- c(-3,3)
sig <- 1

for(i in 1:100){
  j <- sample(1:2,1)
  d[i] <- rnorm(1,m[j],sig)
}

prior_mean <- c(0.1,0.1)
prior_var <- c(10,10)
al <- a2 <- 0.5


inst <- function(x_input){
  dnorm(x_input[1],-3,1)*dnorm(x_input[2],3,1)
}


mean_est <- numeric(100)
## mcmc ##
#
for(k in 1:100){
  
  set.seed(k)
  iter <- 2*10^2
  mc_mu1 <- mc_mu2 <- matrix(0,nrow=iter,ncol=2)
  
  mc_mu1[1,] <- rmvnorm(1,mean=c(-3,2),sigma=diag(0.1^2,2))
  mc_mu2[1,] <- rmvnorm(1,mean=c(-3,2),sigma=diag(0.1^2,2))
  
  mc_est <- matrix(0,nrow=iter,ncol=2)
  
  
  for(j in 2:iter){
    
    mu1 <- mc_mu1[j-1,]
    mu2 <- mc_mu2[j-1,]
    
    z1 <- z2 <- numeric(100)
    # update z
    for(i in 1:100){
      # z1
      p1 <- dnorm(d[i],mu1[1],sig)/2
      p2 <- dnorm(d[i],mu1[2],sig)/2

      p1 <- p1/(p1+p2)
      p2 <- p2/(p1+p2)

      z1[i] <- sample(1:2,1,prob=c(p1,p2))
      
      # z2
      p1 <- dnorm(d[i],mu2[1],sig)/2
      p2 <- dnorm(d[i],mu2[2],sig)/2

      p1 <- p1/(p1+p2)
      p2 <- p2/(p1+p2)

      z2[i] <- sample(1:2,1,prob=c(p1,p2))
    }
    
    # mu1 update
    m1 <- numeric(2)
    s1 <- numeric(2)
    for(i in 1:2){
      n <- sum(z1==i)
      m1[i] <- (prior_var[i]*sum(d[z1==i]) + prior_mean[i]*sig^2)/(n*prior_var[i]+sig^2)
      s1[i] <- (sig^2*(prior_var[i]))/(n*prior_var[i]+sig^2)
    }
    
    m2 <- numeric(2)
    s2 <- numeric(2)
    for(i in 1:2){
      n <- sum(z2==i)
      m2[i] <- (prior_var[i]*sum(d[z2==i]) + prior_mean[i]*sig^2)/(n*prior_var[i]+sig^2)
      s2[i] <- (sig^2*(prior_var[i]))/(n*prior_var[i]+sig^2)
    }
    
    mu1_q <- rmvnorm(1,mean=mu1,sigma=diag(0.01,2))

      num <- al*prod(dnorm(mu1_q,m1,sqrt(s1)))*inst(mu2)+a2*prod(dnorm(mu2,m2,sqrt(s2)))*inst(mu1_q)
      den <- al*prod(dnorm(mu1,m1,sqrt(s1)))*inst(mu2)+a2*prod(dnorm(mu2,m2,sqrt(s2)))*inst(mu1)
      
      prob = num/den
      if(runif(1)<prob) mu1 <- mu1_q else mu1 <- mu1

    
    # mu2
    for(i in 1:100){
      # z1
      p1 <- dnorm(d[i],mu1[1],sig)/2
      p2 <- dnorm(d[i],mu1[2],sig)/2

      p1 <- p1/(p1+p2)
      p2 <- p2/(p1+p2)

      z1[i] <- sample(1:2,1,prob=c(p1,p2))
    }
    
    m1 <- numeric(2)
    s1 <- numeric(2)
    for(i in 1:2){
      n <- sum(z1==i)
      m1[i] <- (prior_var[i]*sum(d[z1==i]) + prior_mean[i]*sig^2)/(n*prior_var[i]+sig^2)
      s1[i] <- (sig^2*(prior_var[i]))/(n*prior_var[i]+sig^2)
    }
    
    mu2_q <- rmvnorm(1,mean=mu2,sigma=diag(0.04,2))
   
      num <- al*prod(dnorm(mu1,m1,sqrt(s1)))*inst(mu2_q)+a2*prod(dnorm(mu2_q,m2,sqrt(s2)))*inst(mu1)
      den <- al*prod(dnorm(mu1,m1,sqrt(s1)))*inst(mu2)+a2*prod(dnorm(mu2,m2,sqrt(s2)))*inst(mu1)
      
      prob = num/den
      if(runif(1)<prob) mu2 <- mu2_q else mu2 <- mu2

    
    p1 <- al* prod(dnorm(mu1,m1,sqrt(s1)))*inst(mu2)
    p2 <- a2* prod(dnorm(mu2,m2,sqrt(s2)))*inst(mu1)
    
    w1 <- p1/(p1+p2)
    w2 <- p2/(p1+p2)
    
    mc_mu1[j,] <- mu1
    mc_mu2[j,] <- mu2
    mc_est[j,] <- w1*mu1 + w2*mu2
    
    
    print(j)
  }
  
  mu1_est <- mean(mc_est[101:iter,1])
  mu2_est <- mean(mc_est[101:iter,2])
  
  mean_est[k] <- 0.5*mu1_est+0.5*mu2_est
  
}

sum(mean_est^2)/100







par(mfrow=c(2,1))
plot(mc_mu1[,1],type="l",ylim=c(-6,6),ylab="",col="red",main="GMSS")
par(new=T)
plot(mc_mu1[,2],type="l",ylim=c(-6,6),ylab="",col="blue")
par(new=T)

plot(mc_mu2[,1],type="l",ylim=c(-6,6),ylab="",col="red",main="")
par(new=T)
plot(mc_mu2[,2],type="l",ylim=c(-6,6),ylab="",col="blue")
par(new=T)

par(mfrow=c(1,1))
plot(mc_est[,1],type="l",ylim=c(-6,6),ylab="",col="red",main="GMSS estimation")
par(new=T)
plot(mc_est[,2],type="l",ylim=c(-6,6),ylab="",col="blue")
par(new=T)


