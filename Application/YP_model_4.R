
##Gompertz model
##Without covariates in a and b 

#Survival function S0(t)
library(msm)
sg=function(t,a,b){
  
  s=exp(-(b/a)*(exp(a*t)-1))
  
  return(s)
}


#long-term survivors based on the Gompertz defective model

p0=function(a,b){
  
  if(a<0) cure=exp(b/a) else cure=0
  return(cure)
  
}


#Hazard function h0(t)

hg=function(t,a,b){
  
  h=b*exp(a*t)
  return(h)
  
}

#Cumulative distribution function


Fg=function(t,a,b){
  
  f=1-exp(-(b/a)*(exp(a*t)-1))
  return(f)
  
}


#Ratio between F0(t) and S0(t)

ratio_g=function(t,a,b){
  
  ratio=Fg(t,a,b)/sg(t,a,b)
  return(ratio)
}






##Yang and Prentice Gompertz defective model


#Survival function S(t|z)

syp=function(t,a,b,psi,phi,z){
  
  lambda=exp(z*psi)
  theta=exp(z*phi)
  
  s=(1+ (lambda/theta)*( Fg(t,a,b)/sg(t,a,b))  )^(-theta)
  
  return(s)
}


#Hazard function h(t|z)

hyp=function(t,a,b,psi,phi,z){
  
  lambda=exp(z*psi)
  theta=exp(z*phi) 
  
  h=( (lambda*theta)/(lambda*Fg(t,a,b)+theta*sg(t,a,b)) )*hg(t,a,b)
  return(h)
}






##Short-term and long-term hazard ratios

short_term_hyp=function(a,b,psi,phi,z){
  
  lambda=exp(z*psi)
  theta=exp(z*phi)
  
  short_term=lambda
  long_term=(lambda*theta)/(lambda+(p0(a,b)*(theta-lambda)))
  
  aux=c(short_term,long_term)
  return(aux)
}


#Long-term survivors - Defective YP model

cure_yp=function(a,b,psi,phi,z){
  
  lambda=exp(z*psi)
  theta=exp(z*phi) 
  
  if(a<0) cure=(1+exp(z*psi-z*phi)*(1-exp(b/a))/(exp(b/a)) )^(-exp(z*phi)) else cure=0
  
  return(cure)
  
}






#log-likelihood function - Gompertz-Yang-Prentice

log.like=function(a,b,psi,phi){

  lambda=exp(z*psi)
  theta=exp(z*phi)
  
  (-1)*( psi*sum(delta*z)+ phi*sum(delta*z) + log(b)*sum(delta) + sum(a*delta*t) 
         - sum(delta*log(lambda*Fg(t,a,b)+theta*sg(t,a,b))) 
         - sum(theta*log(1+(lambda/theta)*(Fg(t,a,b)/sg(t,a,b)) ))  )
  
}





#log-likelihood function - Gompertz-Yang-Prentice - assuming a>0 - no long-term survivors

log.like_gompertz_no_cure=function(a1,b,psi,phi){
  
  lambda=exp(z*psi)
  theta=exp(z*phi)
  a=exp(a1)    #this is to have a>0
  
  (-1)*( psi*sum(delta*z)+ phi*sum(delta*z) + log(b)*sum(delta) + sum(a*delta*t) 
         - sum(delta*log(lambda*Fg(t,a,b)+theta*sg(t,a,b))) 
         - sum(theta*log(1+(lambda/theta)*(Fg(t,a,b)/sg(t,a,b)) ))  )
  
}






#log-likelihood function - Gompertz model

log.like_gompertz=function(a,b){
  
  
  (-1)*(  log(b)*sum(delta) + sum(a*delta*t) 
         - sum(delta*log(Fg(t,a,b)+sg(t,a,b))) 
         - sum(log(1+(Fg(t,a,b)/sg(t,a,b)) ))  )
  
}


#############################
##### Estimated p0 e p1 #####
#############################

est_cure=function(v1_cova){

estimates=c(coef(v1_cova)[1:length(coef(v1_cova))])

p0_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],z=0)
p1_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],z=1)


cure=c(p0_est,p1_est)
return(cure)

       }


################################
#####Standard error p0 e p1#####
################################

ep_cure=function(v1_cova){

ep=numeric()

ep_p0=deltamethod(~( (1+ (exp(0*x3)*(1-exp(x2/x1)))/(exp(0*x4+x2/x1)) )^(-exp(0*x4)) ),coef(v1_cova),vcov(v1_cova))
ep_p1=deltamethod(~( (1+ (exp(1*x3)*(1-exp(x2/x1)))/(exp(1*x4+x2/x1)) )^(-exp(1*x4)) ),coef(v1_cova),vcov(v1_cova))

ep=c(ep_p0,ep_p1)

return(ep)

}






#### Summary

summary_dyp_simple=function(v1_cova){
  
  
  
  criterion=numeric()
  
  estimates=c(coef(v1_cova)[1:length(coef(v1_cova))])
  
  ep=sqrt(diag(vcov(v1_cova)))
  
  p0_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],z=0)
  p1_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],z=1)
  
  estimates[(length(estimates)+1):(length(estimates)+2)]=c(p0_est,p1_est)
  estimates[(length(estimates)+1):(length(estimates)+2)]=c(short_term=short_term_hyp(estimates[1],estimates[2],estimates[3],
                                                                                     estimates[4],z=1)[1],
                                                           long_term=short_term_hyp(estimates[1],estimates[2],estimates[3],estimates[4],z=1)[2])
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  
  ################################
  #####Standard error p0 e p1#####
  ################################
  
  ep_p0=deltamethod(~( (1+ (exp(0*x3)*(1-exp(x2/x1)))/(exp(0*x4+x2/x1)) )^(-exp(0*x4)) ),coef(v1_cova),vcov(v1_cova))
  ep_p1=deltamethod(~( (1+ (exp(1*x3)*(1-exp(x2/x1)))/(exp(1*x4+x2/x1)) )^(-exp(1*x4)) ),coef(v1_cova),vcov(v1_cova))
  
  
  ep[(length(ep)+1):(length(ep)+2)]=c(ep_p0,ep_p1)
  
  
  ###############################################
  #####Standard error short and long-term HR#####
  ###############################################
  
  ep_short=deltamethod(~(exp(1*x3)),coef(v1_cova),vcov(v1_cova))
  ep_long=deltamethod(~(exp(1*x3+1*x4)/(exp(1*x3)+exp(x2/x3)*(exp(1*x4)-exp(1*x3)))),coef(v1_cova),vcov(v1_cova))
  
  ep[(length(ep)+1):(length(ep)+2)]=c(ep_short,ep_long)
  
  
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  for(i in 1:length(estimates)) ic[i,]=estimates[i]+c(-1,1)*qnorm(0.975)*ep[i]
  
  
  ds.out=round(cbind(cbind(estimates),cbind(ep),(ic)),3)
  ds.out
  colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
  name=c("a","b","psi","phi", "p_0","p_1","short HR","long HR")
  rownames(ds.out)<-name
  
  criterion[1]=logLik(v1_cova)
  criterion[2]=AIC(v1_cova)
  
  ds.out1 = round(rbind(criterion[1],criterion[2]),3)
  rownames(ds.out1)<-c("LogLik","AIC")
  colnames(ds.out1)<-c("Criteria")
  
  print(ds.out)
  print(ds.out1)
}



