rm(list=ls())
library(DirichletReg)
library(mvtnorm)

## data ##
set.seed(1224)
n <- 100
d <- numeric(n)
m <- c(-4,-3,3,4)
sig <- 0.4

for(i in 1:100){
  j <- sample(1:4,1)
  d[i] <- rnorm(1,m[j],sig)
}

plot(density(d))


prior_mean <- c(0,0,0)
prior_var <- c(10,10,10)
## mcmc ##
iter <- 10^4
mc_mu <- matrix(0,nrow=iter,ncol=3)

mc_mu[1,] <- rmvnorm(1,mean=c(0,0,0),sigma=diag(0.1^2,3))

for(j in 2:iter){
  
  mu <- mc_mu[j-1,]
  
  z <- numeric(100)
  # update z
  for(i in 1:100){
    p1 <- dnorm(d[i],mu[1],0.4)/3
    p2 <- dnorm(d[i],mu[2],0.4)/3
    p3 <- dnorm(d[i],mu[3],0.4)/3
    
    p1 <- p1/(p1+p2+p3)
    p2 <- p2/(p1+p2+p3)
    p3 <- p3/(p1+p2+p3)
    
    z[i] <- sample(1:3,1,prob=c(p1,p2,p3))
  }
  
  for(i in 1:3){
    n <- sum(z==i)
    m <- (prior_var[i]*sum(d[z==i]) + prior_mean[i]*sig^2)/(n*prior_var[i]+sig^2)
    s <- (sig^2*(prior_var[i]))/(n*prior_var[i]+sig^2)
    mu[i] <- rnorm(1,m,sqrt(s))
  }

  
  mc_mu[j,] <- mu

  print(j)
}


ss <- seq(2000,iter,by=20)
plot(mc_mu[ss,1],type="l",ylim=c(-6,6),ylab="",col="red",main="Ordinary Gibbs")
par(new=T)
plot(mc_mu[ss,2],type="l",ylim=c(-6,6),ylab="",col="blue")
par(new=T)
plot(mc_mu[ss,3],type="l",ylim=c(-6,6),ylab="",col="black")

apply(mc_mu,2,mean)



plot(mc_mu[1:10,1],type="l",ylim=c(-6,6),ylab="",col="red",main="Ordinary Gibbs")
par(new=T)
plot(mc_mu[1:10,2],type="l",ylim=c(-6,6),ylab="",col="blue")
par(new=T)
plot(mc_mu[1:10,3],type="l",ylim=c(-6,6),ylab="",col="black")

