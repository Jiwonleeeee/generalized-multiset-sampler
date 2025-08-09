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
iter <- 10^4 # 10^4
nu <- 0.25

w = 0.2
c = 10

prior <- function(sig2_input){
  1/sig2_input
}

log_lkh <- function(theta_input){
  Epsilon = z - theta_input[1] - theta_input[2]*d
  log_like = 0
  for (i in 1:length(z)){
    log_like = log_like + log( (1-w)*dnorm(Epsilon[i],0,sqrt(theta_input[3])) + w*dnorm(Epsilon[i],0,c*sqrt(theta_input[3])) )
  }
  return(log_like)
}

inst1 <- function(theta_input){
  # theta_input = c( beta0, beta1, sigma2 )
  return(dmvnorm(theta_input[1:2],mean=c(2.31,0.89),sigma=diag(nu^2,2))*dgamma(theta_input[3],2,2))
}

inst2 <- function(theta_input){
  # theta_input = c( beta0, beta1, sigma2 )
  return(dmvnorm(theta_input[1:2],mean=c(5.41,-0.41),sigma=diag(nu^2,2))*dgamma(theta_input[3],2,2))
}

mc_theta1 <- mc_theta2 <- matrix(0,nrow=iter,ncol=3)

b1 <- b2 <-  numeric(iter)
w1s <- w2s <- numeric(iter)
count <- numeric(iter)
p1s <- p2s <- numeric(iter)

# initial value
theta1 = mc_theta1[1,] <- c(2.31,0.89,0.75^2)
theta2 = mc_theta2[1,] <- c(5.45,-0.41,1.03^2)

for(i in 2:iter){
  
  # theta1 update - a
  theta1_q <- c(rnorm(1,theta1[1],0.2),theta1[2:3])
  
  num <- exp(log_lkh(theta1_q))*prior(theta1_q[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1_q)
  den <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  prob <- num/den
  if(runif(1)<=prob){
    theta1 <- theta1_q
  }
  
  # theta1 update - b
  theta1_q <- c(theta1[1],rnorm(1,theta1[2],0.1),theta1[3])
  
  num <- exp(log_lkh(theta1_q))*prior(theta1_q[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1_q)
  den <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  prob <- num/den
  if(runif(1)<=prob){
    theta1 <- theta1_q
  }
  
  # theta1 update - c
  theta1_q <- c(theta1[1:2],rlnorm(1,log(theta1[3]),1.5))
  
  num <- exp(log_lkh(theta1_q))*prior(theta1_q[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1_q)
  den <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  num = num * dlnorm(theta1[3],log(theta1_q[3]),1.5)
  den = den * dlnorm(theta1_q[3],log(theta1[3]),1.5)
  
  prob <- num/den
  if(runif(1)<=prob){
    theta1 <- theta1_q
  }
  
  # theta2 update - a
  theta2_q <- c(rnorm(1,theta2[1],0.2),theta2[2:3])
  
  num <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2_q)+exp(log_lkh(theta2_q))*prior(theta2_q[3])*inst1(theta1)
  den <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  prob <- num/den
  if(runif(1)<=prob){
    theta2 <- theta2_q
  }
  
  # theta2 update - b
  theta2_q <- c(theta2[1],rnorm(1,theta2[2],0.1),theta2[3])
  
  num <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2_q)+exp(log_lkh(theta2_q))*prior(theta2_q[3])*inst1(theta1)
  den <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  prob <- num/den
  if(runif(1)<=prob){
    theta2 <- theta2_q
  }
  
  # theta2 update - c
  theta2_q <- c(theta2[1:2],rlnorm(1,log(theta2[3]),1.5))
  
  num <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2_q)+exp(log_lkh(theta2_q))*prior(theta2_q[3])*inst1(theta1)
  den <- exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)+exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  num = num * dlnorm(theta2[3],log(theta2_q[3]),1.5)
  den = den * dlnorm(theta2_q[3],log(theta2[3]),1.5)
  
  prob <- num/den
  if(runif(1)<=prob){
    theta2 <- theta2_q
  }
  
  # Store 
  mc_theta1[i,] <- theta1
  mc_theta2[i,] <- theta2
  
  # 
  
  # logp11 <- log_lkh(theta1)+log(prior(theta1[3]))+log(inst2(theta2))
  # logp22 <- log_lkh(theta2)+log(prior(theta2[3]))+log(inst1(theta1))
  # 
  # logMax = max(logp11,logp22)
  # 
  # # exp(logp11-logMax)
  # # exp(logp22-logMax)
  # 
  # w1 = exp(logp11-logMax) / (exp(logp11-logMax)+exp(logp22-logMax))
  # w2 = exp(logp22-logMax) / (exp(logp11-logMax)+exp(logp22-logMax))
  
  w1_tilde = exp(log_lkh(theta1))*prior(theta1[3])*inst2(theta2)
  w2_tilde = exp(log_lkh(theta2))*prior(theta2[3])*inst1(theta1)
  
  w1 = w1_tilde / (w1_tilde+w2_tilde)
  w2 = w2_tilde / (w1_tilde+w2_tilde)
  
  b1[i] <- w1*theta1[1]+w2*theta2[1]
  b2[i] <- w1*theta1[2]+w2*theta2[2]
  
  w1s[i] = w1
  w2s[i] = w2 
  
  print(c(i,round(w1,2),round(w2,2)))
  
}


y1_s <- mc_theta1[,1] #b01
y2_s <- mc_theta2[,1] #b02




mid1 <- hist(y1_s,breaks=seq(0,8.5,0.05),prob=T)$mid

den1 <- hist(y1_s,breaks=seq(0,8.5,0.05),prob=T)$density
den2 <- hist(y2_s,breaks=seq(0,8.5,0.05),prob=T)$density


rgtend <- numeric(length(mid1))

for(i in 1:length(rgtend)){
  rgtend[i] <- (mid1[i]+mid1[i+1])/2
}
rgtend[length(rgtend)] <- mid1[length(mid1)]

cdf <- numeric(length(rgtend))
for(i in 1:length(rgtend)){
  temp <- numeric(iter)
  for(j in 1:iter){
    temp[j] <- w1s[j]*(y1_s[j]<rgtend[i])+w2s[j]*(y2_s[j]<rgtend[i])
  }
  cdf[i] <- sum(temp)/iter
}


pdf <- numeric(length(cdf))
pdf[1] <- 0

for(i in 2:length(cdf)){
  pdf[i] <- cdf[i]-cdf[i-1]
}

plot(mid1,pdf/0.05,type='h',xlab="y",ylab="prob")








par(mfrow=c(1,1))
plot(b1,b2,ylim=c(-1.3,1.5),xlim=c(0,10),cex=0.3,pch=20)

par(mfrow=c(1,2))
plot(w1s,ylim=c(0,1));plot(w2s,ylim=c(0,1))
# 
ee <- expression(beta[0])
plot(mc_theta1[,1],type="l",ylim=c(0,8),ylab=ee,main="k=1")
plot(mc_theta2[,1],type="l",ylim=c(0,8),ylab=ee,main="k=2")

ee <- expression(beta[1])
plot(mc_theta1[,2],type="l",ylim=c(-1,4),ylab=ee,main="k=1")
plot(mc_theta2[,2],type="l",ylim=c(-1,4),ylab=ee,main="k=2")
par(mfrow=c(1,1))
# 
# 
# 
# b01 <- mc_theta1[,1]
# b02 <- mc_theta2[,1]
# b11 <- mc_theta1[,2]
# b12 <- mc_theta2[,2]
# 
# hist(c(b01,b02))
# hist(c(b11,b12))
# 
# 


# 
# 
# sd1 <- sqrt(mc_theta1[,3]*((1-w)+w*c^2))
# sd2 <- sqrt(mc_theta2[,3]*((1-w)+w*c^2))
# 
# mean1 <- b01+b11*d
# mean2 <- b02+b12*d
# 
# lkh1 <- lkh2 <- numeric(10^5)
# for(i in 1:10^5){
#   lkh1[i] <- sum(log(dnorm(z,mean1[i],sd1[i])))
#   lkh2[i] <- sum(log(dnorm(z,mean2[i],sd2[i])))
# }
# par(mfrow=c(1,2))
# plot(lkh1);plot(lkh2)
# range(lkh1)
# range(lkh2)
# 
# range(sd1);range(sd2)
# plot(sd1);plot(sd2)
# plot(mean1,ylim=c(-5,20));plot(mean2,ylim=c(-5,20))
