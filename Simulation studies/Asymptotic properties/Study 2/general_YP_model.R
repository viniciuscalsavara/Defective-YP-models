

#######################################
#######################################
###Covariate a and b, lambda and phi###
#######################################
#######################################

##Gompertz model


#Survival function S0(t)

sg=function(t,a0,a1,b0,b1,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  s=exp(-(b/a)*(exp(a*t)-1))
  
  return(s)
}


#long-term survivors based on the Gompertz defective model

p0=function(a0,a1,b0,b1,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  if(a<0) cure=exp(b/a) else cure=0
  return(cure)
  
}


#Hazard function h0(t)

hg=function(t,a0,a1,b0,b1,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  
  h=b*exp(a*t)
  
  return(h)
}

#Cumulative distribution function


Fg=function(t,a0,a1,b0,b1,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  
  f=1-exp(-(b/a)*(exp(a*t)-1))
  
  return(f)
}


#Ratio between F0(t) and S0(t)

ratio_g=function(t,a0,a1,b0,b1,z){

  ratio=Fg(t,a0,a1,b0,b1,z)/sg(t,a0,a1,b0,b1,z)
  
  return(ratio)
}






##Yang and Prentice Gompertz defective model


#Survival function S(t|z)

syp=function(t,a0,a1,b0,b1,psi0, psi1,phi0,phi1,z){
  

  lambda=exp(psi0 + z*psi1)
  theta=exp(phi0 + z*phi1)
  
  s=(1+ (lambda/theta)*( Fg(t,a0,a1,b0,b1,z)/sg(t,a0,a1,b0,b1,z))  )^(-theta)
  
  return(s)
}


#Hazard function h(t|z)

hyp=function(t,a0,a1,b0,b1,psi0,psi1,phi0,phi1,z){

  lambda=exp(psi0 + z*psi1)
  theta=exp(phi0 + z*phi1)
  
  h=( (lambda*theta)/(lambda*Fg(t,a0,a1,b0,b1,z)+theta*sg(t,a0,a1,b0,b1,z)) )*hg(t,a0,a1,b0,b1,z)
  return(h)
}



##Short-term and long-term hazard ratios

short_term_hyp=function(a0,a1,b0,b1,psi0,psi1,phi0,phi1,t){

  short_term=hyp(t=0,a0,a1,b0,b1,psi0,psi1,phi0,phi1,z=1)/hyp(t=0,a0,a1,b0,b1,psi0,psi1,phi0,phi1,z=0)
  long_term=hyp(t,a0,a1,b0,b1,psi0,psi1,phi0,phi1,z=1)/hyp(t,a0,a1,b0,b1,psi0,psi1,phi0,phi1,z=0)
  
  aux=cbind(short_term,long_term)
  colnames(aux)<-c("Short-term","Long-term")
  rownames(aux)<-c("") 
  return(aux)
}



##Hazard ratio between two groups - defective YP Gompertz model


hrt=function(par,t){
  
  coef=par
  
  part1=exp(coef[6]+coef[8]+coef[4]+coef[2]*t)
  part2=exp(coef[5])+(exp(coef[7])-exp(coef[5]))*sg(t,coef[1],coef[2],coef[3],coef[4],z=0)
  
  part3=exp(coef[5]+coef[6])
  part4=(exp(coef[7]+coef[8])-exp(coef[5]+coef[6]))*sg(t,coef[1],coef[2],coef[3],coef[4],z=1)
  
  hr=(part1*part2)/(part3+part4)
  return(hr)
}




#Long-term survivors - Defective YP model

cure_yp=function(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z){
  
  a=a0+a1*z
  b=exp(b0+b1*z)
  lambda=exp(psi0 + z*psi1)
  theta=exp(phi0 + z*phi1)
  
  if(a<0) cure=(1+exp(psi0+z*psi1-phi0-z*phi1)*(1-exp(b/a))/(exp(b/a)) )^(-exp(phi0+z*phi1)) else cure=0
  
  return(cure)
  
}



#log-likelihood function

log.like=function(a0,a1,b0,b1,psi0,psi1,phi0,phi1){

  a=a0+a1*z
  b=exp(b0+b1*z)
  
  lambda=exp(psi0 + z*psi1)
  theta=exp(phi0 + z*phi1)
  
  (-1)*( sum( delta*(psi0+z*psi1))+ sum( delta*(phi0+phi1*z) ) + sum(delta*log(b)) + sum(a*delta*t) 
         - sum(delta*log(lambda*Fg(t,a0,a1,b0,b1,z)+theta*sg(t,a0,a1,b0,b1,z))) 
         - sum(theta*log(1+(lambda/theta)*(Fg(t,a0,a1,b0,b1,z)/sg(t,a0,a1,b0,b1,z)) ))  )
  
}




####  Covariate in all parameters (general setting)

summary_dyp_general=function(v1_cova){
  
  criterion=numeric()
  
  estimates=c(coef(v1_cova)[1:length(coef(v1_cova))])
  
  ep=sqrt(diag(vcov(v1_cova)))
  
  p0_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],estimates[6],estimates[7],estimates[8],z=0)
  p1_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],estimates[6],estimates[7],estimates[8],z=1)
  
  estimates[(length(estimates)+1):(length(estimates)+2)]=c(p0_est,p1_est)
  #estimates[(length(estimates)+1):(length(estimates)+2)]=c(short_term=short_term_hyp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],estimates[6],estimates[7],estimates[8],t=0)[1],
  #                 long_term=short_term_hyp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],estimates[6],estimates[7],estimates[8],t=21.45654)[2])
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  
  ################################
  #####Standard error p0 e p1#####
  ################################
  
  ep_p0=deltamethod(~((1+((exp(x5+0*x6))/(exp(x7+0*x8)))*( (1-exp( exp((x3+0*x4))/(x1+0*x2)))/(exp( exp(x3+0*x4)/(x1+0*x2))) ))^(-exp(x7+0*x8))),coef(v1_cova),vcov(v1_cova))
  ep_p1=deltamethod(~((1+((exp(x5+1*x6))/(exp(x7+1*x8)))*( (1-exp( exp((x3+1*x4))/(x1+1*x2)))/(exp( exp(x3+1*x4)/(x1+1*x2))) ))^(-exp(x7+1*x8))),coef(v1_cova),vcov(v1_cova))
  
  
  ep[(length(ep)+1):(length(ep)+2)]=c(ep_p0,ep_p1)
  
  
  ###############################################
  #####Standard error short and long-term HR#####
  ###############################################
  
  #ep_short=deltamethod(~(exp(1*x4)),coef(v1_cova),vcov(v1_cova))
  #ep_long=deltamethod(~(exp(1*x4+1*x5)/(exp(1*x4)+exp(x3/(x1+1*x2))*(exp(1*x5)-exp(1*x4)))),coef(v1_cova),vcov(v1_cova))
  
  #ep[8:9]=c(ep_short,ep_long)
  
  
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  for(i in 1:length(estimates)) ic[i,]=estimates[i]+c(-1,1)*qnorm(0.975)*ep[i]
  
  
  ds.out=round(cbind(cbind(estimates),cbind(ep),(ic)),3)
  ds.out
  colnames(ds.out) <- c('Estimate', 'Std Error', '95CI lower','95CI upper')
  name=c("a0","a1","b0","b1","psi0","psi1","phi0","phi1", "p_0","p_1")
  rownames(ds.out)<-name
  
  criterion[1]=logLik(v1_cova)
  criterion[2]=AIC(v1_cova)
  
  ds.out1 = round(rbind(criterion[1],criterion[2]),3)
  rownames(ds.out1)<-c("LogLik","AIC")
  colnames(ds.out1)<-c("Criteria")
  
  print(ds.out)
  print(ds.out1)
}
