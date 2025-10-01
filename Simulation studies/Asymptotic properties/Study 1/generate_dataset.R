



###without covariate in a and b

geradora_v0=function(a,b,psi,phi,z,u){
  
  lambda=exp(z*psi)
  theta=exp(z*phi)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_v0=function(a,b,psi,phi,z){
  
  lambda=exp(z*psi)
  theta=exp(z*phi) 
  
  if(a<0) cure=(1+exp(z*psi-z*phi)*(1-exp(b/a))/(exp(b/a)) )^(-exp(z*phi)) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset_v0=function(n,a,b,psi,phi){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z=rbinom(n,1,0.7438382) #covariate#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_v0(a,b,psi,phi,z[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_v0(a,b,psi,phi,z[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z)
  return(aux)
  
  
}






## dataset### 

#two-arm randomized controlled trial

dataset_v0_balanced=function(n,a,b,psi,phi){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z=rbinom(n,1,0.5) #covariate#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_v0(a,b,psi,phi,z[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_v0(a,b,psi,phi,z[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z)
  return(aux)
  
  
}




#####################
#Covariate in a only#
#####################

geradora=function(a0,a1,b,psi,phi,z,u){
  
  a=a0+a1*z
  lambda=exp(z*psi)
  theta=exp(z*phi)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0=function(a0,a1,b,psi,phi,z){
  a=a0+a1*z
  lambda=exp(z*psi)
  theta=exp(z*phi) 
  
  if(a<0) cure=(1+exp(z*psi-z*phi)*(1-exp(b/a))/(exp(b/a)) )^(-exp(z*phi)) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset=function(n,a0,a1,b,psi,phi){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()

  
  u=runif(n)
  z=rbinom(n,1,0.5) #covariate#
  c=runif(n,0,10)
  
  for(i in 1:n){

      prop=p0(a0,a1,b,psi,phi,z[i]) 
      u1=runif(1,prop,1)
      t1=ifelse(u[i]<prop, 10^5, geradora(a0,a1,b,psi,phi,z[i],u1) )
      t[i]=min(t1,c[i])
      delta[i]=ifelse(t1<c[i],1,0)
      
               }
    

  aux=data.frame(t,delta,z)
  return(aux)
  
  
}







##########################
##########################
###Covariate in a and b###
##########################
##########################


geradora_v2=function(a0,a1,b0,b1,psi,phi,z,u){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  lambda=exp(z*psi)
  theta=exp(z*phi)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_v2=function(a0,a1,b0,b1,psi,phi,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  lambda=exp(z*psi)
  theta=exp(z*phi) 
  
  if(a<0) cure=(1+exp(z*psi-z*phi)*(1-exp(b/a))/(exp(b/a)) )^(-exp(z*phi)) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset_v2=function(n,a0,a1,b0,b1,psi,phi){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z=rbinom(n,1,0.2561618) #covariate#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_v2(a0,a1,b0,b1,psi,phi,z[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_v2(a0,a1,b0,b1,psi,phi,z[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z)
  return(aux)
  
  
}













#####################################
#####################################
###Covariate in a, b, psi, and phi###
#####################################
#####################################


geradora_full=function(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z,u){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  lambda=exp(psi0+z*psi1)
  theta=exp(phi0+z*phi1)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_full=function(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  lambda=exp(psi0 + z*psi1)
  theta=exp(phi0 + z*phi1) 
  
  if(a<0) cure=(1+exp(psi0+z*psi1-phi0-z*phi1)*(1-exp(b/a))/(exp(b/a)) )^(-exp(phi0+z*phi1)) else cure=0
  return(cure)
  
}

## dataset### 

dataset_full=function(n,a0,a1,b0,b1,psi0,psi1,phi0,phi1){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z=rbinom(n,1,0.7438382) #covariate#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_full(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_full(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z)
  return(aux)
  
  
}









##########################
##########################
###Covariate in a and b###
##########################
##########################


geradora_v3=function(a0,a1,a2,a3,b0,b1,b2,b3,psi1,psi2,psi3,phi1,phi2,phi3,z1,z2,z3,u){
  
  a=a0+a1*z1+a2*z2+a3*z3
  b=exp(b0+b1*z1+b2*z2+b3*z3)
  lambda=exp(z1*psi1+z2*psi2+z3*psi3)
  theta=exp(z1*phi1+z2*phi2+z3*phi3)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_v3=function(a0,a1,a2,a3,b0,b1,b2,b3,psi1,psi2,psi3,phi1,phi2,phi3,z1,z2,z3){
  
  a=a0+a1*z1+a2*z2+a3*z3
  b=exp(b0+b1*z1+b2*z2+b3*z3)
  lambda=exp(z1*psi1+z2*psi2+z3*psi3)
  theta=exp(z1*phi1+z2*phi2+z3*phi3) 
  
  if(a<0) cure=(1+(lambda/theta)*(1-exp(b/a))/(exp(b/a)) )^(-theta) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset_v3=function(n,a0,a1,a2,a3,b0,b1,b2,b3,psi1,psi2,psi3,phi1,phi2,phi3){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z1=rbinom(n,1,0.5) #covariate#
  z2=rbinom(n,1,0.5) #covariate#
  z3=rbinom(n,1,0.5) #covariate#
  
  c=runif(n,0,10)
  
  for(i in 1:n){
    
    prop=p0_v3(a0,a1,a2,a3,b0,b1,b2,b3,psi1,psi2,psi3,phi1,phi2,phi3,z1[i],z2[i],z3[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_v3(a0,a1,a2,a3,b0,b1,b2,b3,psi1,psi2,psi3,phi1,phi2,phi3,z1[i],z2[i],z3[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z1,z2,z3)
  return(aux)
  
  
}








#####################################
###Covariate in a and 2 covariates###
#####################################


geradora_2cov=function(a0,a1,a2,b,psi1,psi2,phi1,phi2,z1,z2,u){
  
  a=a0+a1*z1+a2*z2
  lambda=exp(z1*psi1+z2*psi2)
  theta=exp(z1*phi1+z2*phi2)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_2cov=function(a0,a1,a2,b,psi1,psi2,phi1,phi2,z1,z2){
  a=a0+a1*z1+a2*z2
  lambda=exp(z1*psi1+z2*psi2)
  theta=exp(z1*phi1+z2*phi2) 
  
  if(a<0) cure=(1+exp(z1*psi1+z2*psi2-z1*phi1-z2*phi2)*(1-exp(b/a))/(exp(b/a)) )^(-exp(z1*phi1+z2*phi2)) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset_2cov=function(n,a0,a1,a2,b,psi1,psi2,phi1,phi2){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z1=rbinom(n,1,0.2943) #covariate1#
  z2=rbinom(n,1,0.7202) #covariate2#
  #z2=rnorm(n) #covariate2#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_2cov(a0,a1,a2,b,psi1,psi2,phi1,phi2,z1[i],z2[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_2cov(a0,a1,a2,b,psi1,psi2,phi1,phi2,z1[i],z2[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z1,z2)
  return(aux)
  
  
}








########################################
###Covariate in a and b: 2 covariates###
########################################


geradora_2cov_ab=function(a0,a1,a2,b0,b1,b2,psi1,psi2,phi1,phi2,z1,z2,u){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  lambda=exp(z1*psi1+z2*psi2)
  theta=exp(z1*phi1+z2*phi2)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_2cov_ab=function(a0,a1,a2,b0,b1,b2,psi1,psi2,phi1,phi2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  lambda=exp(z1*psi1+z2*psi2)
  theta=exp(z1*phi1+z2*phi2) 
  
  if(a<0) cure=(1+exp(z1*psi1+z2*psi2-z1*phi1-z2*phi2)*(1-exp(b/a))/(exp(b/a)) )^(-exp(z1*phi1+z2*phi2)) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset_2cov_ab=function(n,a0,a1,a2,b0,b1,b2,psi1,psi2,phi1,phi2){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z1=rbinom(n,1,0.2943) #covariate1#
  z2=rbinom(n,1,0.7202) #covariate2#
  #z2=rnorm(n) #covariate2#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_2cov_ab(a0,a1,a2,b0,b1,b2,psi1,psi2,phi1,phi2,z1[i],z2[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_2cov_ab(a0,a1,a2,b0,b1,b2,psi1,psi2,phi1,phi2,z1[i],z2[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z1,z2)
  return(aux)
  
  
}



















########################################
### 2 covariates with intercept in all parameters###
########################################


geradora_2cov_all=function(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1,z2,u){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2)
  
  aux=(1/a)*log( (a/b)*log( 1+(theta/lambda)*(u^(-1/theta)-1) )+1 )
  
  return(aux)
}



###Long-term survivors - Defective YP ###


#Long-term survivors - Defective YP model

p0_2cov_all=function(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2) 
  
  if(a<0) cure=(1+exp(psi0+z1*psi1+z2*psi2-phi0-z1*phi1-z2*phi2)*(1-exp(b/a))/(exp(b/a)) )^(-exp(phi0+z1*phi1+z2*phi2)) else cure=0
  
  return(cure)
  
}

## dataset### 

dataset_2cov_all=function(n,a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2){
  
  
  c=numeric()
  t=numeric()
  delta=numeric()
  
  
  u=runif(n)
  z1=rbinom(n,1,0.7438382) #covariate1#
  #z2=rbinom(n,1,0.7202) #covariate2#
  z2=rnorm(n) #covariate2#
  c=runif(n,0,20)
  
  for(i in 1:n){
    
    prop=p0_2cov_all(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1[i],z2[i]) 
    u1=runif(1,prop,1)
    t1=ifelse(u[i]<prop, 10^5, geradora_2cov_all(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1[i],z2[i],u1) )
    t[i]=min(t1,c[i])
    delta[i]=ifelse(t1<c[i],1,0)
    
  }
  
  
  aux=data.frame(t,delta,z1,z2)
  return(aux)
  
  
}





