rm(list=ls())
set.seed(1215)
library(mvtnorm)

# generating dataset
d <- numeric(50)
z <- numeric(50)

d[1:40] <- runif(40,1,4)
z[1:40] <- rnorm(40,2+d[1:40],0.6)

d[41:50] <- rnorm(10,7,0.1)
z[41:50] <- rnorm(10,2,0.1)

data <- as.data.frame(cbind(d,z))

sub <- data[1:40,]

plot(d,z,xlim=c(0,8),ylim=c(0,8))
abline(lm(z~d,data=sub),col="red",lwd=2)
abline(lm(z~d,data=data),col="blue",lwd=2)


####### 
iter <- 10^4
nu <- 1

  alpha1 <- 1/2
  alpha2 <- 1/2
  w = 0.2
  c = 10

  prior <- function(sig){
    1/sig
  }
  
  lkh <- function(theta){
    beta0 <- theta[1]
    beta1 <- theta[2]
    sigma2 <- theta[3]
    
    mean <- beta0+beta1*d
    sd <- sqrt(sigma2*((1-w)+w*c^2))
    return(prod(dnorm(z,mean,sd)))
  }
  
  inst1 <- function(x){
    beta <- x[1:2]
    sig <- x[3]
    return(dmvnorm(beta,mean=c(2.31,0.89),sigma=diag(nu,2))*dgamma(sig,2,2))
  }
  
  inst2 <- function(x){
    beta <- x[1:2]
    sig <- x[3]
    return(dmvnorm(beta,mean=c(5.41,-0.41),sigma=diag(nu,2))*dgamma(sig,2,2))
  }
  
  mc_theta1 <- mc_theta2 <- matrix(0,nrow=iter,ncol=3)
  
  # initial value
  mc_theta1[1,] <- c(2.31,0.89,0.75^2)
  mc_theta2[1,] <- c(5.45,-0.41,1.03^2)
  
  for(i in 2:iter){
    theta1 <- mc_theta1[i-1,]
    theta2 <- mc_theta2[i-1,]
    
    # theta1 update
    theta1_q <- c(rnorm(1,theta1[1],0.2),rnorm(1,theta1[2],0.1),rlnorm(1,log(theta1[3]),1.5))
    
    num <- alpha1*lkh(theta1_q)*prior(theta1_q[3])*inst2(theta2)+alpha2*lkh(theta2)*prior(theta2[3])*inst1(theta1_q)
    den <- alpha1*lkh(theta1)*prior(theta1[3])*inst2(theta2)+alpha2*lkh(theta2)*prior(theta2[3])*inst1(theta1)
    
    prob <- num/den
    if(runif(1)<=prob){
      theta1 <- theta1_q
    }
    else{
      theta1 <- theta1
    }
    
    # theta2 update
    theta2_q <- c(rnorm(1,theta2[1],0.2),rnorm(1,theta2[2],0.1),rlnorm(1,log(theta2[3]),1.5))
    
    num <- alpha1*lkh(theta1)*prior(theta1[3])*inst2(theta2_q)+alpha2*lkh(theta2_q)*prior(theta2_q[3])*inst1(theta1)
    den <- alpha1*lkh(theta1)*prior(theta1[3])*inst2(theta2)+alpha2*lkh(theta2)*prior(theta2[3])*inst1(theta1)
    
    prob <- num/den
    if(runif(1)<=prob){
      theta2 <- theta2_q
    }
    else{
      theta2 <- theta2
    }
    
    mc_theta1[i,] <- theta1
    mc_theta2[i,] <- theta2
    
    print(i)
    
  }
  
  
  
wgt <- function(t1,t2){
  
  p1 <- alpha1*lkh(t1)*prior(t1[3])*inst2(t2)
  p2 <- alpha2*lkh(t2)*prior(t2[3])*inst1(t1)
  
  w1 <- p1/(p1+p2)
  w2 <- p2/(p1+p2)
  
  return(list(w1=w1,w2=w2))
  
}


b1 <- b2 <-  numeric(iter)

for(i in 1:iter){
  w1 <- wgt(mc_theta1[i,],mc_theta2[i,])$w1
  w2 <- wgt(mc_theta1[i,],mc_theta2[i,])$w2
  
  b1[i] <- w1*mc_theta1[i,1]+w2*mc_theta2[i,1]
  b2[i] <- w1*mc_theta1[i,2]+w2*mc_theta2[i,2]
  print(i)
}

plot(b1,b2,ylim=c(-1,1),xlim=c(0,8))


exp1 <- expression(hat(beta[0]))
exp2 <- expression(hat(beta[1]))

b1 <- c(mc_theta1[,1],mc_theta2[,1])
b2 <- c(mc_theta1[,2],mc_theta2[,2])
par(mfrow=c(1,2))
hist(b1,main=exp1,xlab=exp1);hist(b2,main=exp2,xlab=exp2)


