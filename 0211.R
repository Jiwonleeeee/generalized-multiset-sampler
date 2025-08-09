
true_mu_vec = c(-3,3)
true_sig_vec = c(1,1)



f1_mean = c(-3,-2,-1)
f1_sd <- f2_sd <- c(1,1.5,3)
f2_mean = c(3,2,-1)

mean_mse <- var_mse <- numeric(3)


  
  target_y_den <- function(y_input){
    0.5*dnorm(y_input,true_mu_vec[1],true_sig_vec[1])+0.5*dnorm(y_input,true_mu_vec[2],true_sig_vec[2])
  }
  
  f1 <- function(y1_input){
    dnorm(y1_input,f1_mean[1],f1_sd[1])
  }
  
  f2 <- function(y2_input){
    dnorm(y2_input,f2_mean[1],f2_sd[1])
  }
  
  K = 1
  iter = 100000
  y1_s <- y2_s <- numeric(iter)
  w1_s <- w2_s <- numeric(iter)
  iter_save = matrix(0,nrow=(iter-100),ncol=K)
  for(j in 1:K){
    
    mc_save = matrix(0,nrow=iter,ncol=2)
    y_est = numeric(iter)
    mc_save[1,] = runif(2,-3,3)
    y1 = mc_save[1,1]; y2 = mc_save[1,2]
    
    for(i in 2:iter){
      
      # y1 update
      # proposal
      y1_q = rnorm(1,y1,0.5)
      
      # acceptance rate
      num = target_y_den(y1_q)*f2(y2)+target_y_den(y2)*f1(y1_q)
      den = target_y_den(y1)*f2(y2)+target_y_den(y2)*f1(y1)
      prob = num/den
      
      if(runif(1)<prob) y1 = y1_q
      
      # y2 update
      # proposal
      y2_q = rnorm(1,y2,0.5)
      
      # acceptance rate
      num = target_y_den(y1)*f2(y2_q)+target_y_den(y2_q)*f1(y1)
      den = target_y_den(y1)*f2(y2)+target_y_den(y2)*f1(y1)
      prob = num/den
      
      if(runif(1)<prob) y2 = y2_q
      
      # weight
      ww1 = 0.5*target_y_den(y1)*f2(y2)
      ww2 = 0.5*target_y_den(y2)*f1(y1)
      
      w1 = ww1/(ww1+ww2)
      w2 = ww2/(ww1+ww2)
      
      y_est[i] = w1*y1 + w2*y2
      y1_s[i] = y1; y2_s[i]=y2
      w1_s[i] = w1; w2_s[i]=w2
    }
    
    iter_save[,j] = y_est[101:iter]
    print(j)
  }
  
  
  plot(density(iter_save[,K]))

  plot(y1_s[10000:iter],type="l",ylim=c(-6,6),ylab="",col="red",main="y1 and y2")
  par(new=T)
  plot(y2_s[10000:iter],type="l",ylim=c(-6,6),ylab="",col="blue")
  
  hist(iter_save[,1],main="1st setting",xlab="y")
  par(mfrow=c(1,2))
  plot(w1_s,main="w1")
  plot(w2_s,main="w2")
  
  
hist(y1_s);hist(y2_s)

mid1 <- hist(y1_s,breaks=seq(-8,8,0.05),prob=T,ylim=c(0,0.2))$mid
mid2 <- hist(y2_s,breaks=seq(-8,8,0.05),prob=T,ylim=c(0,0.2))$mid

den1 <- hist(y1_s,breaks=seq(-8,8,0.05),prob=T,ylim=c(0,0.2))$density
den2 <- hist(y2_s,breaks=seq(-8,8,0.05),prob=T,ylim=c(0,0.2))$density


rgtend <- numeric(length(mid1))

for(i in 1:length(rgtend)){
  rgtend[i] <- (mid1[i]+mid1[i+1])/2
}
rgtend[length(rgtend)] <- 8

cdf <- numeric(length(rgtend))
for(i in 1:length(rgtend)){
  temp <- numeric(iter)
  for(j in 1:iter){
    temp[j] <- w1_s[j]*(y1_s[j]<rgtend[i])+w2_s[j]*(y2_s[j]<rgtend[i])
  }
  cdf[i] <- sum(temp)/iter
}

plot(cdf)

pdf <- numeric(length(cdf))
pdf[1] <- 0

for(i in 2:length(cdf)){
  pdf[i] <- cdf[i]-cdf[i-1]
}

plot(mid1,pdf/0.05,type='h',xlab="y",xlim=c(-8,8),ylim=c(0,0.25),ylab="prob")
hist(y1_s,freq = F,ylim=c(0,0.35));hist(y2_s,freq = F,ylim=c(0,0.35))
plot(y1_s,type="l");plot(y2_s,type="l")
