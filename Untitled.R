set.seed(1)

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

