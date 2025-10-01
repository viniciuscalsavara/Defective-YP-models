
# Weibull distribution


# Cumulative distribution function#


acum=function(t,a,b){
  
  aux=1-exp(-(t/b)^a)
  return(aux)
  
                    }


# Survival function

surv_weibull=function(t,a,b){
  
  aux=exp(-(t/b)^a)
  return(aux)
                            }





##Simulated datasets: Weibull distribution

df_weibull<-function(sample_size,cov_rate,shape0,scale0,shape1,scale1){
  
  y=numeric()
  p=numeric()
  n <- sample_size
  x <- rbinom(n,1,prob=cov_rate)
  
  for(i in 1:length(x)){
    if(x[i]==0) y[i] = rweibull(1, shape = shape0, scale = scale0) else y[i] = rweibull(1, shape = shape1, scale = scale1)
  }
  
  
  c <- runif(n, 0,22)
  t <- ifelse(y<c,y,c)
  
  d <- ifelse(y < c, 1, 0)
  data <- data.frame(z = x, t = t, delta = d)
  
  return(data)
  
}
