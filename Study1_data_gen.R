# install.packages("Matrix")
library(mvtnorm)
library(Matrix)

set.seed(960202)
N = 500
K = 3
p = 4
time = 10
n_i = rep(10,500)
p_kgm = 0.5

# true
t_b1 = c(0.3,-0.1,0.2,0.3)
t_b2 = c(0.2,-0.1,0.2,0.3)
t_b3 = c(0.2,-0.2,0.2,0.4)
t_beta <- rbind(t_b1,t_b2,t_b3)

t_alpha_mat = matrix(c(0.3,0.4,0.1,0.1,0.3,0.1,0.1,0.3,0.2),nrow=3,ncol=3,byrow=T)

t_lambda1 = c(0.1,0.2)
t_lambda2 = c(0.2,-0.1)
t_lambda3 = c(0.1,0.1)
t_lambda <- rbind(t_lambda1,t_lambda2,t_lambda3)

t_v = c(-0.5,-0.4,-0.3)

# X
X <- array(0,c(N,p,time)) # 500 x 4 x 10 (i,p,t)
for(i in 1:time){
  X[,1,i] = rep(1,N)
  X[,2,i] = sample(c(0,1),N,replace=T,prob=c(0.5,0.5))
  X[,3,i] = rnorm(N,0,1)
  X[,4,i] = X[,2,i] * X[,3,i]
}

# X array -> list
X_list <- list()
for(i in 1:N){
  temp <- kronecker(diag(3),t(X[i,,1]))
  for(j in 2:time){
    temp <- rbind(temp,kronecker(diag(3),t(X[i,,j])))
  }
  X_list[[i]] <- temp
}


t_w21 = pi* ( exp(t_v[2]+t_v[1])/ (exp(t_v[2]+t_v[1])+1) )
t_w31 = pi* ( exp(t_v[3]+t_v[1])/ (exp(t_v[3]+t_v[1])+1) )
t_w32 = pi* ( exp(t_v[3]+t_v[2])/ (exp(t_v[3]+t_v[2])+1) )



h_it <- matrix(0,nrow=N,ncol=time) # 500 x 10 matrix
for(i in 1:time){
  h_it[,i] <- X[,2,i]
}

# obtain true sigma -> generate y
Sigma <- array(0,c(N,K,time)) # (i,k,t) = (j,k,i)
for(i in 1:time){
  for(j in 1:N){
    for(k in 1:K){
      Sigma[j,k,i] <- exp(t_lambda[k,1]+t_lambda[k,2]*h_it[j,i])
    }
  }
}

# generate y ... no we have to define phi first
T_i <- matrix(0,nrow=K*time,ncol=K*time) # dim T_i : 30x30
diag(T_i) = rep(1,30)
for(i in 2:time){
  j = i-1
  T_i[c((3*i-2):(3*i)), c( (3*j-2):(3*j))] = -t_alpha_mat
}



# generate y
data_y <- array(0,c(N,K,time)) # subject, response, time

# t=1
for(i in 1:N){
  for(j in 1:K){
    data_y[i,j,1] = sum(X[i,,1]*t_beta[j,]) + rnorm(1,0,sd=Sigma[i,j,1])
  }
}

# t=2
for(t in 2:time){
  for(i in 1:N){
    for(k in 1:K){
      j = t-1
      sum = 0
      for(g in 1:K){
        sum = sum + t_alpha_mat[k,g]*(data_y[i,g,j]-sum(X[i,,j]*t_beta[g,]))
      }
      data_y[i,k,t] = sum(X[i,,t]*t_beta[k,]) + sum + rnorm(1,0,sd=Sigma[i,k,t])
    }
  }
}
