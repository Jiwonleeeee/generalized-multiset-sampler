
var_ftn <- function(x){
  
  min <- min(range(y1_s),range(y2_s))-1
  max <- max(range(y1_s),range(y2_s))+1
  
  mid1 <- hist(y1_s,breaks=seq(min,max,x),prob=T)$mid
  
  den1 <- hist(y1_s,breaks=seq(min,max,x),prob=T)$density
  den2 <- hist(y2_s,breaks=seq(min,max,x),prob=T)$density
  
  
  rgtend <- numeric(length(mid1))
  
  for(i in 1:length(rgtend)){
    rgtend[i] <- (mid1[i]+mid1[i+1])/2
  }
  rgtend[length(rgtend)] <- mid1[length(mid1)]
  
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
  
  return(sum(mid1^2*pdf))
  
}
