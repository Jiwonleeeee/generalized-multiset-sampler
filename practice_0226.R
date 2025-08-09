rm(list=ls())

target_ftn <- function(x_input){
  0.2*dnorm(x_input,-2,1)+0.8*dnorm(x_input,2,1)
}

iter = 10^4
save_x <- numeric(iter)
save_x[1] <- x <- runif(1,-5,0)

count_reject = 0

for(i in 2:iter){
  
  x_q <- rnorm(1,x,2)
  if(x_q < 0){
    prob = target_ftn(x_q)/target_ftn(x)
    if(runif(1)<prob){
      x = x_q
    }
    else count_reject <- count_reject+1
  }
  else count_reject <- count_reject+1
  
  save_x[i] = x
  
  print(i)
  
}
hist(save_x,prob=T)
count_reject/iter


