

##Gompertz model


#Survival function S0(t)

sg=function(t,a0,a1,a2,b0,b1,b2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  s=exp(-(b/a)*(exp(a*t)-1))
  return(s)
}


#long-term survivors based on the Gompertz defective model

p0=function(a0,a1,a2,b0,b1,b2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  if(a<0) cure=exp(b/a) else cure=0
  return(cure)
  
}


#Hazard function h0(t)

hg=function(t,a0,a1,a2,b0,b1,b2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  h=b*exp(a*t)
  return(h)
}

#Cumulative distribution function


Fg=function(t,a0,a1,a2,b0,b1,b2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  f=1-exp(-(b/a)*(exp(a*t)-1))
  
  return(f)
}


#Ratio between F0(t) and S0(t)

ratio_g=function(t,a0,a1,a2,b0,b1,b2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  ratio=Fg(t,a0,a1,a2,b0,b1,b2,z1,z2)/sg(t,a0,a1,a2,b0,b1,b2,z1,z2)
  
  return(ratio)
}




##Yang and Prentice Gompertz defective model


#Survival function S(t|z)

syp=function(t,a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2)
  
  s=(1+ (lambda/theta)*( Fg(t,a0,a1,a2,b0,b1,b2,z1,z2)/sg(t,a0,a1,a2,b0,b1,b2,z1,z2))  )^(-theta)
  
  return(s)
}


#Hazard function h(t|z)

hyp=function(t,a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2)
  
  h=( (lambda*theta)/(lambda*Fg(t,a0,a1,a2,b0,b1,b2,z1,z2)+theta*sg(t,a0,a1,a2,b0,b1,b2,z1,z2)) )*hg(t,a0,a1,a2,b0,b1,b2,z1,z2)
  return(h)
  
}






##Short-term and long-term hazard ratios

short_term_hyp=function(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1,z2){
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2)
  
  short_term=lambda
  long_term=(lambda*theta)/(lambda+(p0(a0,a1,b0,b1,b2,psi0,psi1,psi2,z1,z2)*(theta-lambda)))
  
  aux=c(short_term,long_term)
  return(aux)
}


#Long-term survivors - Defective YP model

cure_yp=function(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2,z1,z2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2)
  
  if(a<0) cure=(1+exp(psi0+z1*psi1+z2*psi2-phi0-z1*phi1-z2*phi2)*(1-exp(b/a))/(exp(b/a)) )^(-exp(phi0+z1*phi1+z2*phi2)) else cure=0
  
  return(cure)
  
}



#log-likelihood function

log.like=function(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2){
  
  a=a0+a1*z1+a2*z2
  b=exp(b0+b1*z1+b2*z2)
  
  lambda=exp(psi0+z1*psi1+z2*psi2)
  theta=exp(phi0+z1*phi1+z2*phi2)
  
  (-1)*( sum(delta*(psi0+z1*psi1+z2*psi2))+ sum(delta*(phi0+phi1*z1+phi2*z2) ) + sum(delta*log(b)) + sum(a*delta*t) 
         - sum(delta*log(lambda*Fg(t,a0,a1,a2,b0,b1,b2,z1,z2)+theta*sg(t,a0,a1,a2,b0,b1,b2,z1,z2))) 
         - sum(theta*log(1+(lambda/theta)*(Fg(t,a0,a1,a2,b0,b1,b2,z1,z2)/sg(t,a0,a1,a2,b0,b1,b2,z1,z2)) ))  )
  
}


