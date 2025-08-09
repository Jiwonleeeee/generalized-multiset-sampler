rm(list=ls())
mypackages<-c("quantreg","MASS")
for (p in mypackages){
  if(!require(p, character.only = TRUE)){
    install.packages(p)
    library(p, character.only = TRUE)
  }
}


set.seed(1215)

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


### find the instrumental density of beta
## quantile reg
R <- 100
b0 <- b1 <- sig <- numeric(R)
for(i in 1:R){
  sub_data <- data[sample(1:50,25),]
  init <- rq(z~d,data=sub_data,tau=0.5)$coefficients # hat(beta_0),hat(beta_1)
  mode <- rlm(z~d,data=data,init=init)
  coeff <- mode %>% coefficients %>% as.numeric
  b0[i] <- coeff[1];b1[i] <- coeff[2]
  resid <- mode %>% resid
  sig[i] <- mean(resid^2)
}


