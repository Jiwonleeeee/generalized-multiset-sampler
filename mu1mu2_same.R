
true_mu_vec = c(-3,3)
true_sig_vec = c(1,1)



f1_mean = c(-3,-2,-1)
f1_sd <- f2_sd <- c(1,1.5,3)
f2_mean = c(3,2,-1)

mean_mse <- var_mse <- numeric(3)
save_mean <- save_var <- matrix(0,nrow=1000,ncol=3)

for(k in 1:3){
  
  target_y_den <- function(y_input){
    0.5*dnorm(y_input,true_mu_vec[1],true_sig_vec[1])+0.5*dnorm(y_input,true_mu_vec[2],true_sig_vec[2])
  }
  
  f1 <- function(y1_input){
    dnorm(y1_input,f1_mean[k],f1_sd[k])
  }
  
  f2 <- function(y2_input){
    dnorm(y2_input,f2_mean[k],f2_sd[k])
  }
  
  K = 1000
  iter = 200
  mean_vec <- var_vec <- numeric(K)
  
  
  for(j in 1:K){
    
    y1_s <- y2_s <- w1_s <- w2_s <- numeric(iter)
    temp = runif(2,-3,3)
    y1 = temp[1]; y2 = temp[2]
    
    for(i in 2:iter){
      
      y12_q <- c(rnorm(1,y1,0.5),rnorm(1,y2,0.5))
      
      num = target_y_den(y12_q[1])*f2(y12_q[2])+target_y_den(y12_q[2])*f1(y12_q[1])
      den = target_y_den(y1)*f2(y2)+target_y_den(y2)*f1(y1)
      prob = num/den
      
      if(runif(1)<prob){
        y1 = y12_q[1]
        y2 = y12_q[2]
      }
      
      # weight
      ww1 = 0.5*target_y_den(y1)*f2(y2)
      ww2 = 0.5*target_y_den(y2)*f1(y1)
      
      w1 = ww1/(ww1+ww2)
      w2 = ww2/(ww1+ww2)
      
      y1_s[i] = y1
      y2_s[i] = y2
      w1_s[i] = w1
      w2_s[i] = w2
      
    }
    
    
    mean_vec[j] <- mean_ftn(1)
    var_vec[j] <- var_ftn(1)-(mean_vec[j])^2
    
    print(j)
  }
  save_mean[,k] <- mean_vec
  save_var[,k] <- var_vec
  #M
  
  mean_mse[k] = sum(mean_vec^2)/K
  var_mse[k] = sum((var_vec-10)^2)/K
  
  
}

mean_mse;var_mse

par(mfrow=c(3,2))
hist(save_mean[,1],breaks=seq(-4,4.5,length=20));hist(save_var[,1])
hist(save_mean[,2],breaks=seq(-4,4.5,length=20));hist(save_var[,2])
hist(save_mean[,3],breaks=seq(-4,4.5,length=20));hist(save_var[,3])
par(mfrow=c(1,1))


par(mfrow=c(3,2))
hist(save_mean[,1]);hist(save_var[,1])
hist(save_mean[,2]);hist(save_var[,2])
hist(save_mean[,3]);hist(save_var[,3])
par(mfrow=c(1,1))