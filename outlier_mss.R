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
iter <- 10^5
nu <- 0.25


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


mc_theta1 <- mc_theta2 <- matrix(0,nrow=iter,ncol=3)

# initial value
mc_theta1[1,] <- c(2.31,0.89,0.75^2)
mc_theta2[1,] <- c(5.45,-0.41,1.03^2)

for(i in 2:iter){
  theta1 <- mc_theta1[i-1,]
  theta2 <- mc_theta2[i-1,]
  
  
  j <- sample(c(1,2),1)
  if(j==1){
    # theta1 update
    theta1_q <- c(rnorm(1,theta1[1],0.2),rnorm(1,theta1[2],0.1),rlnorm(1,log(theta1[3]),1.5))
    
    num <- lkh(theta1_q)*prior(theta1_q[3])+lkh(theta2)*prior(theta2[3])
    den <- lkh(theta1)*prior(theta1[3])+lkh(theta2)*prior(theta2[3])
    
    prob <- num/den
    if(runif(1)<=prob){
      theta1 <- theta1_q
    }
    else{
      theta1 <- theta1
    }
  }
  else{
    # theta2 update
    theta2_q <- c(rnorm(1,theta2[1],0.2),rnorm(1,theta2[2],0.1),rlnorm(1,log(theta2[3]),1.5))
    
    num <- lkh(theta1)*prior(theta1[3])+lkh(theta2_q)*prior(theta2_q[3])
    den <- lkh(theta1)*prior(theta1[3])+lkh(theta2)*prior(theta2[3])
    
    prob <- num/den
    if(runif(1)<=prob){
      theta2 <- theta2_q
    }
    else{
      theta2 <- theta2
    }
  }

  
  mc_theta1[i,] <- theta1
  mc_theta2[i,] <- theta2
  
  print(i)
  
}

y1 <- mc_theta1[20000:iter,1]
y2 <- mc_theta2[20000:iter,1]

mid1 <- hist(y1,breaks=seq(-10,10,0.1),prob=T,ylim=c(0,0.2))$mid
mid2 <- hist(y2,breaks=seq(-10,10,0.1),prob=T,ylim=c(0,0.2))$mid

den1 <- hist(y1,breaks=seq(-10,10,0.1),prob=T,ylim=c(0,0.2))$density
den2 <- hist(y2,breaks=seq(-10,10,0.1),prob=T,ylim=c(0,0.2))$density
den3 <- hist(y3,breaks=seq(-10,10,0.1),prob=T,ylim=c(0,0.2))$density

hat_y <- (den1+den2+den3)/3


# for csc
library(pracma)
# marginal of y, unnormalized
f3 <- function(y){
  (sqrt(pi)*exp(-csc(y)^10/4)*(erf((csc(y)^5+20)/2)-erf((csc(y)^5-20)/2)))/2
}
plz <- seq(-10,10,0.1)



par(mfrow=c(2,1))
exp1 <- expression(hat(pi)(y)==1/3~sum(hat(pi)(y[k])))
plot(plz,f3(plz)/7.955182,type="l",main=exp1,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")
par(new=T)
plot(mid1,hat_y,type='h',main=exp1,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")

exp2 <- expression(hat(pi)[MSS](y))
hat_y2 <- (hat_y-1/30)*3
plot(plz,f3(plz)/7.955182,type="l",main=exp2,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")
par(new=T)
plot(mid1,hat_y2,type='h',main=exp2,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")
