library(dplyr)
# initial

joint_xy <- function(x,y){
  exp(-x^2/2)*exp(-((1/sin(y))^5-x)^2/2)
}

x <- seq(-10,10,0.1)
y <- seq(-10,10,0.1)
z <- matrix(0,nrow=length(x),ncol=length(y))

for(i in 1:length(x)){
  for(j in 1:length(y)){
    z[i,j] <- joint_xy(x[i],y[j])
  }
}
# contour plot
contour(y,x,z)


alpha <- c(1/3,1/3,1/3)

set.seed(1)
iter <- 10^6

save_s <- matrix(0,nrow=iter,ncol=3)
save_x <- numeric(0)
save_w <- matrix(0,nrow=iter,ncol=3)

save_s[1,] <- rnorm(3)
save_x[1] <- rnorm(1)


for(i in 2:iter){
  
  s <- save_s[i-1,]
  x <- save_x[i-1]
  w <- save_w[i-1,]

  
  
  # update x
  x_star <- rnorm(1,x,sd=0.5)
  
  prob_num <- sum(joint_xy(x_star,s))
  prob_den <- sum(joint_xy(x,s))
  
  x <- ifelse(runif(1)<=(prob_num/prob_den),x_star,x)
  
 for(j in 1:3){
   
   # generate y_j^star and s_star
   y <- s[j]
   y_star <- rnorm(1,y,sd=0.5)
   
   if(y_star< -10| y_star>10){
     s <- s
   }
   else{
     
     s_star <- replace(s,j,y_star)
     
     # update s
     prob_num <- sum(joint_xy(x,s_star))
     prob_den <- sum(joint_xy(x,s))
     
     if(runif(1)<=(prob_num/prob_den)){
       s <- s_star
     }
     else{
       s <- s
     }
   }
   w[j] <- alpha[j]*joint_xy(x,s[j])
   
 }
  w <- c(w[1]/(w[1]+w[2]+w[3]),w[2]/(w[1]+w[2]+w[3]),w[3]/(w[1]+w[2]+w[3]))
  save_w[i,] <- w
  save_s[i,] <- s
  save_x[i] <- x
  
  print(i)
}
y1 <- save_s[20000:iter,1];y2 <- save_s[20000:iter,2];y3 <- save_s[20000:iter,3]


mid1 <- hist(y1,breaks=seq(-10,10,0.05),prob=T,ylim=c(0,0.2))$mid
mid2 <- hist(y2,breaks=seq(-10,10,0.05),prob=T,ylim=c(0,0.2))$mid
mid3 <- hist(y3,breaks=seq(-10,10,0.05),prob=T,ylim=c(0,0.2))$mid

den1 <- hist(y1,breaks=seq(-10,10,0.05),prob=T,ylim=c(0,0.2))$density
den2 <- hist(y2,breaks=seq(-10,10,0.05),prob=T,ylim=c(0,0.2))$density
den3 <- hist(y3,breaks=seq(-10,10,0.05),prob=T,ylim=c(0,0.2))$density

hat_y <- (den1+den2+den3)/3


rgtend <- numeric(length(mid1))

for(i in 1:length(rgtend)){
  rgtend[i] <- (mid1[i]+mid1[i+1])/2
}
rgtend[length(rgtend)] <- 10

cdf <- numeric(length(rgtend))
for(i in 1:length(rgtend)){
  temp <- numeric(iter)
  for(j in 1:iter){
    temp[j] <- save_w[j,1]*(save_s[j,1]<rgtend[i])+save_w[j,2]*(save_s[j,2]<rgtend[i])+save_w[j,3]*(save_s[j,3]<rgtend[i])
  }
  cdf[i] <- sum(temp)/iter
}

plot(cdf)

pdf <- numeric(length(cdf))
pdf[1] <- 0

for(i in 2:length(cdf)){
  pdf[i] <- cdf[i]-cdf[i-1]
}



# for csc
library(pracma)
# marginal of y, unnormalized
f3 <- function(y){
  (sqrt(pi)*exp(-csc(y)^10/4)*(erf((csc(y)^5+20)/2)-erf((csc(y)^5-20)/2)))/2
}
plz <- seq(-10,10,0.1)



par(mfrow=c(3,1))
exp1 <- expression(hat(pi)(y)==1/3~sum(hat(pi)(y[k])))
plot(plz,f3(plz)/7.955182,type="l",main=exp1,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")
par(new=T)
plot(mid1,hat_y,type='h',main=exp1,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")

exp2 <- expression(hat(pi)[MSS](y))
hat_y2 <- (hat_y-1/30)*3
plot(plz,f3(plz)/7.955182,type="l",main=exp2,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")
par(new=T)
plot(mid1,hat_y2,type='h',main=exp2,xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")


plot(plz,f3(plz)/7.955182,type="l",main="GMSS",xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")
par(new=T)
plot(mid1,pdf/0.05,type='h',xlab="y",xlim=c(-10,10),ylim=c(-0.05,0.25),ylab="prob")







