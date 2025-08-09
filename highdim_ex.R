rm(list=ls())

library(mvtnorm)
set.seed(010722)

## hello universe

# parameters
mu1 = c(0.03,-0.06,-0.24,-1.39,0.52,0.61,1.26,-0.71,-1.38,-1.53)
mu2 = mu1-6
d = length(mu1)
Sigma1 = diag(1,d)
Sigma2 = diag(4,d)

M = 20
t = 200
tau = 1


# functions
target_ftn <- function(z_input){
  0.5*dmvnorm(z_input,mean=mu1,sigma=Sigma1)+0.5*dmvnorm(z_input,mean=mu2,sigma=Sigma2)
}

distance_ftn <- function(m_star_input,m_prime_input,z_input,sigma_input){
  z_mstar = z_input[m_star_input,]
  z_mprime = z_input[m_prime_input,]
  sigma_mstar = sigma_input[,,m_star_input]
  sigma_mprime = sigma_input[,,m_prime_input]
  
  count <- 0
  for(i in 1:d){
    if( abs(z_mstar[i]-z_mprime[i]) < ( sqrt(sigma_mstar[i,i]) + sqrt(sigma_mprime[i,i]) ) )
      count = count+1
  }
  return(count)
}


################ heuristic step 1 ################

# heuristic mcmc storage
mc_run = array(0,dim=c(2*t,d,M))

# heuristic MCMC iteration
for(i in 1:M){
  
  # initial value of z
  if(runif(1)<=0.5) z = rmvnorm(1,mean=mu1,sigma=Sigma1) else z = rmvnorm(1,mean=mu2,sigma=Sigma2)
  mc_run[1,,i] = z
  
  for(j in 2:(t*2)){
    
    z_q = rmvnorm(1, mean=z, sigma=diag(tau^2,d))
    prob = target_ftn(z_q)/target_ftn(z)
    
    if(runif(1)<=prob) z = z_q
    
    mc_run[j,,i] = z
  }
  print(i)
}
# remove burn-in
mc_run = mc_run[(t+1):(2*t),,] # dim 200 x 10 x M(=20)

# sample mean z_m & sample covariance sigma_m for m= 1,...,M
sample_mean_z = matrix(0,nrow=M,ncol=d)
sample_cov_z = array(0,dim=c(d,d,M))

for(i in 1:M){
  sample_mean_z[i,] = apply(mc_run[,,i],2,mean)
  sample_cov_z[,,i] = cov(mc_run[,,i])
} 

################ heuristic step 2 ################ 

groups = list()
rest = 1:M
indi = 1
while(sum(rest)!=0){
  
  rest_vec = rest[rest!=0]
  m_star = rest_vec[1]
  m_tilde = rest_vec[-1]
  
  temp = numeric(M)
  
  for(i in m_tilde)
    if( distance_ftn(m_star,i,sample_mean_z,sample_cov_z)==d ) temp[i] = i
  
  groups[indi][[1]] = c(m_star,temp[temp!=0])
  
  print(indi)
  rest[groups[indi][[1]]] = 0
  
  indi = indi + 1
  
}

################ heuristic step 3 ################ 
G = length(groups)

merge_set = list()
for(i in 1:G){
  merge_set[i][[1]] = apply(mc_run[,,groups[i][[1]]],2,c)
}

sample_mean_mu = matrix(0,nrow=G,ncol=d)
sample_cov_mu = array(0,dim=c(d,d,G))

for(i in 1:G){
  sample_mean_mu[i,] = apply(merge_set[i][[1]],2,mean)
  sample_cov_mu[,,i] = cov(merge_set[i][[1]])
}

################ heuristic step 4 ################ 
inst <- function(z_input){
  sum = 0
  for(i in 1:G){
    sum = sum + dmvnorm(z_input,sample_mean_mu[i,],sample_cov_mu[,,i])
  }
  sum = sum / G
  return(sum)
}


################ GMSS ################ 3 multiset elements (k=3)
# iteration 5000, 20  chains

iter = 5000
true_z <- matrix(0,nrow=iter,ncol=d)
for(i in 1:iter){
  if(runif(1)<=0.5) true_z[i,] = rmvnorm(1,mean=mu1,sigma=Sigma1)
  else true_z[i,] = rmvnorm(1,mean=mu2,sigma=Sigma2)
}
mean_mat <- matrix(0,nrow=20,ncol=d)

##
for(j in 1:20){
  
mc_z1 <- mc_z2 <- mc_z3 <- matrix(0,nrow=iter,ncol=d)
wgt <- matrix(0,nrow=iter,ncol=3)
z_est_mat <- matrix(0,nrow=iter,ncol=d)

z1 <- mc_z1[1,] <- sample_mean_mu[1,]
z2 <- mc_z2[1,] <- sample_mean_mu[2,]
z3 <- mc_z3[1,] <- sample_mean_mu[3,]

for(i in 2:iter){
  
  # update z1
  z1_q = rmvnorm(1,mean=z1,sigma = diag(1,d))
  
  num = target_ftn(z1_q)*inst(z2)*inst(z3)+target_ftn(z2)*inst(z1_q)*inst(z3)+target_ftn(z3)*inst(z1_q)*inst(z2)
  den = target_ftn(z1)*inst(z2)*inst(z3)+target_ftn(z2)*inst(z1)*inst(z3)+target_ftn(z3)*inst(z1)*inst(z2)
  
  prob = num/den
  if(runif(1)<prob) z1 = z1_q
  
  # update z2
  z2_q = rmvnorm(1,mean=z2,sigma = diag(1,d))
  
  num = target_ftn(z1)*inst(z2_q)*inst(z3)+target_ftn(z2_q)*inst(z1)*inst(z3)+target_ftn(z3)*inst(z1)*inst(z2_q)
  den = target_ftn(z1)*inst(z2)*inst(z3)+target_ftn(z2)*inst(z1)*inst(z3)+target_ftn(z3)*inst(z1)*inst(z2)
  
  prob = num/den
  if(runif(1)<prob) z2 = z2_q
  
  # update z3
  z3_q = rmvnorm(1,mean=z3,sigma = diag(1,d))
  
  num = target_ftn(z1)*inst(z2)*inst(z3_q)+target_ftn(z2)*inst(z1)*inst(z3_q)+target_ftn(z3_q)*inst(z1)*inst(z2)
  den = target_ftn(z1)*inst(z2)*inst(z3)+target_ftn(z2)*inst(z1)*inst(z3)+target_ftn(z3)*inst(z1)*inst(z2)
  
  prob = num/den
  if(runif(1)<prob) z3 = z3_q
  
  w1_a = target_ftn(z1)*inst(z2)*inst(z3)
  w2_a = target_ftn(z2)*inst(z1)*inst(z3)
  w3_a = target_ftn(z3)*inst(z1)*inst(z2)
  
  w1 = w1_a/(w1_a+w2_a+w3_a)
  w2 = w2_a/(w1_a+w2_a+w3_a)
  w3 = w3_a/(w1_a+w2_a+w3_a)
  
  z_est = w1*z1 + w2*z2 + w3*z3
  
  # save
  z_est_mat[i,] = z_est
  mc_z1[i,] = z1; mc_z2[i,] = z2; mc_z3[i,] = z3
  wgt[i,1] = w1; wgt[i,2] = w2; wgt[i,3] = w3
  
}
mean_mat[j,] <- apply(z_est_mat,2,mean)

print(j)
}

apply(mean_mat,2,mean)
apply(true_z,2,mean)


## contour plot ##
par(mfrow=c(1,2))
mar_z1 = seq(-12,4,0.7)
mar_z2 = seq(-12,4,0.7)

margin_12 <- function(z1_input,z2_input){
  0.5*dmvnorm(c(z1_input,z2_input),mu1[1:2],sigma=diag(1,2))+0.5*dmvnorm(c(z1_input,z2_input),mu2[1:2],sigma=diag(4,2))
}
z_output <- matrix(0,nrow=length(mar_z1),ncol=length(mar_z2))
for(i in 1:length(mar_z1)){
  for(j in 1:length(mar_z2)){
    z_output[i,j] <- margin_12(mar_z1[i],mar_z2[j])
  }
}

contour(mar_z1,mar_z2,z_output,xlim=c(-13,4),ylim=c(-13,4),zlim=c(0.0001,0.1),xaxt="n", yaxt="n")

x_axis_tick=seq(-12,4,by=4)
y_axis_tick=seq(-12,4,by=4)

axis(side=1,at=x_axis_tick)
axis(side=2,at=y_axis_tick)
#### marginal instrumental density
margin_f12 <- function(z1_input,z2_input){
  sum = 0
  for(i in 1:G){
    sum = sum + dmvnorm(c(z1_input,z2_input),sample_mean_mu[i,1:2],sample_cov_mu[1:2,1:2,i])
  }
  sum = sum / G
  return(sum)
}
z_output <- matrix(0,nrow=length(mar_z1),ncol=length(mar_z2))
for(i in 1:length(mar_z1)){
  for(j in 1:length(mar_z2)){
    z_output[i,j] <- margin_f12(mar_z1[i],mar_z2[j])
  }
}

contour(mar_z1,mar_z2,z_output,xlim=c(-13,4),ylim=c(-13,4),zlim=c(0.0001,0.1),xaxt="n", yaxt="n")
points(sample_mean_mu[1,1],sample_mean_mu[1,2],pch=20)
text(sample_mean_mu[1,1],sample_mean_mu[1,2],"1",pos=3)
points(sample_mean_mu[2,1],sample_mean_mu[2,2],pch=20)
text(sample_mean_mu[2,1],sample_mean_mu[2,2],"2",pch=20,pos=3)
points(sample_mean_mu[3,1],sample_mean_mu[3,2],pch=20)
text(sample_mean_mu[3,1],sample_mean_mu[3,2],"3",pch=20,pos=3)


x_axis_tick=seq(-12,4,by=4)
y_axis_tick=seq(-12,4,by=4)

axis(side=1,at=x_axis_tick)
axis(side=2,at=y_axis_tick)
