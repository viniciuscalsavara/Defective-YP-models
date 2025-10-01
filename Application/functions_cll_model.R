

######################
### CLL gamma model ##
######################


#############################
####### Log-Log model  ######
######  Gamma frailty #######
#############################


###Cumulative hazard function (baseline)###


risco_int=function(alpha0,alpha1,lambda,beta,x,t){
  alpha=alpha0+alpha1*x
  risco_log=function(t) lambda*exp(-exp(alpha*t+beta*x))    
  
  aux=integrate(risco_log, lower=0,upper=t)$value
  return(aux)
  
}



##Hazard function -  Log-log Gama##


risco_gama=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  
  alpha=alpha0+alpha1*x
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=lambda*exp(-exp(alpha*t[i]+beta*x))/(1+sigma*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))
    
  }
  
  return(aux)
  
}



##Survival function - Log-log - Gamma##

sob_gama=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=(1+sigma*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))^(-1/sigma)
    
  }
  
  return(aux)
  
  
}


#Long-term survivors#

p0=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  
  aux=numeric()
  alpha=numeric()
  
  for(i in 1:length(x)){
    alpha=alpha0+alpha1*x[i]
    risco_log=function(t) exp(-exp(alpha*t+beta*x[i]))    
    
    aux1=lambda*integrate(risco_log, lower=0,upper=t)$value
    aux[i]=(1+sigma*aux1)^(-1/sigma)
  }
  return(aux)
  
  
}




#########################################
##Loglik function - Log-log Gama Model ##
#########################################


funcao1=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]=(cens[i]+1/sigma)* log(1+sigma*risco_int(alpha0,alpha1,lambda,beta,x[i],t[i])     )
  return(sum(aux))  
  
}



log.like_gama=function(alpha0,alpha1,lambda,beta,sigma){
  
  alpha=alpha0+alpha1*x
  (-1)*( sum(cens*log(lambda)) -sum(cens*exp(alpha*t+x*beta)) - funcao1(alpha0,alpha1,lambda,beta,sigma,x,t))
  
}








####################
### Log-Log model###
####################


##Baseline hazard function - Log-log##


risco_basal=function(alpha0,alpha1,beta,x,t){
  alpha=alpha0+alpha1*x
  aux=exp(-exp(alpha*t+beta*x))
  return(aux)
  
}


## Baseline cumulative hazard function - Log-log##


risco_basal_ac=function(alpha0,alpha1,beta,x,t){
  alpha=alpha0+alpha1*x
  risco_log=function(t) exp(-exp(alpha*t+beta*x))    
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=integrate(risco_log, 0,t[i])$value
    
  }
  
  return(aux)
  
}


##Baseline Survival function - Log-log##

sob_basal=function(alpha0,alpha1,beta,x,t){
  
  aux=exp(-risco_basal_ac(alpha0,alpha1,beta,x,t))
  return(aux)
  
}





risco_int=function(alpha0,alpha1,beta,x,t){
  alpha=alpha0+alpha1*x
  risco_log=function(t) exp(-exp(alpha*t+beta*x))    
  
  aux=integrate(risco_log, lower=0,upper=t)$value
  return(aux)
  
}


int1_log=function(alpha0,alpha1,beta,x,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]=-risco_int(alpha0,alpha1,beta,x[i],t[i])
  return(sum(aux))  
  
}


##Loglik function - Log-log model##

log.like_cll=function(alpha0,alpha1,beta){
  alpha=alpha0+alpha1*x
  (-1)*(  -sum(cens*exp(alpha*t+x*beta)) + int1_log(alpha0,alpha1,beta,x,t) )
  
}






#############################
####Log-Log lambda model ####
#############################


risco_basal0=function(alpha,lambda,beta,x,t){
  
  aux=lambda*exp(-exp(alpha*t+beta*x))
  return(aux)
  
}

risco_basal=function(alpha0,alpha1,lambda,beta,x,t){
  alpha=alpha0+alpha1*x
  aux=lambda*exp(-exp(alpha*t+beta*x))
  return(aux)
  
}


risco_basal_ac=function(alpha0,alpha1,lambda,beta,x,t){
  alpha=alpha0+alpha1*x
  risco_log=function(t) lambda*exp(-exp(alpha*t+beta*x))    
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=integrate(risco_log, 0,t[i])$value
    
  }
  
  return(aux)
  
}



risco_basal_ac0=function(alpha,lambda,beta,x,t){
  
  risco_log=function(t) lambda*exp(-exp(alpha*t+beta*x))    
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=integrate(risco_log, 0,t[i])$value
    
  }
  
  return(aux)
  
}


sob_basal=function(alpha0,alpha1,lambda,beta,x,t){
  
  aux=exp(-risco_basal_ac(alpha0,alpha1,lambda,beta,x,t))
  return(aux)
  
}


sob_basal0=function(alpha,lambda,beta,x,t){
  
  aux=exp(-risco_basal_ac0(alpha,lambda,beta,x,t))
  return(aux)
  
}


risco_int=function(alpha0,alpha1,lambda,beta,x,t){
  alpha=alpha0+alpha1*x
  risco_log=function(t) lambda*exp(-exp(alpha*t+beta*x))    
  
  aux=integrate(risco_log, lower=0,upper=t)$value
  return(aux)
  
}


int1_log_cov=function(alpha0,alpha1,alpha2,alpha3,lambda,beta,beta2,beta3,x1,x2,x3,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]=-risco_int_cova(alpha0,alpha1,alpha2,alpha3,lambda,beta,beta2,beta3,x1[i],x2[i],x3[i],t[i])
  return(sum(aux))  
  
}


int1_log=function(alpha0,alpha1,lambda,beta,x,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]=-risco_int(alpha0,alpha1,lambda,beta,x[i],t[i])
  return(sum(aux))  
  
}

##Loglik function - Extended Log-log model##

log.like_extended_cll=function(alpha0,alpha1,lambda,beta){
  alpha=alpha0+alpha1*x
  (-1)*( sum(cens*log(lambda)) -sum(cens*exp(alpha*t+x*beta)) + int1_log(alpha0,alpha1,lambda,beta,x,t) )
  
}




##Hazard function - Gamma log-log model##


risco_gama=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  alpha=alpha0+alpha1*x
  
  aux=numeric()
  
  
  for(i in 1:length(t)){
    
    aux[i]=lambda*exp(-exp(alpha*t[i]+beta*x))/(1+sigma*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))
    
  }
  
  return(aux)
  
}



##Survival function - Log-log - Gamma model##

sob_gama=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=(1+sigma*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))^(-1/sigma)
    
  }
  
  return(aux)
  
  
  
}



##########################################
##Loglik function - Log-log Gamma Model ##
##########################################


funcao1=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]=(cens[i]+1/sigma)* log(1+sigma*risco_int(alpha0,alpha1,lambda,beta,x[i],t[i])     )
  return(sum(aux))  
  
}



log.like_gama=function(alpha0,alpha1,lambda,beta,sigma){
  
  alpha=alpha0+alpha1*x
  (-1)*( sum(cens*log(lambda)) -sum(cens*exp(alpha*t+x*beta)) - funcao1(alpha0,alpha1,lambda,beta,sigma,x,t))
  
}


#############################
#### Log-Log model lambda####
######Inv. Gaussian ########
#############################


risco_ig=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  alpha=alpha0+alpha1*x
  
  aux=numeric()
  
  
  for(i in 1:length(t)){
    
    aux[i]=lambda*exp(-exp(alpha*t[i]+beta*x))/(1+2*sigma*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))^0.5
    
  }
  
  return(aux)
  
}



sob_ig=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=exp((1/sigma)*(1-sqrt(1+2*sigma*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))))
    
  }
  
  return(aux)
  
  
  
}



#########################################
##Loglik function - Log-log I.G. model ##
#########################################


funcao2=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]=cens[i]* log(1+2*sigma*risco_int(alpha0,alpha1,lambda,beta,x[i],t[i])     )
  return(sum(aux))  
  
}



funcao3=function(alpha0,alpha1,lambda,beta,sigma,x,t){
  aux=numeric()
  for (i in 1:length(t))    aux[i]= (1/sigma)*( 1-sqrt(1+2*sigma*risco_int(alpha0,alpha1,lambda,beta,x[i],t[i]) ) )    
  return(sum(aux))  
  
}


log.like_ig=function(alpha0,alpha1,lambda,beta,sigma){
  
  alpha=alpha0+alpha1*x
  (-1)*( sum(cens*log(lambda)) -sum(cens*exp(alpha*t+x*beta)) - 0.5*funcao2(alpha0,alpha1,lambda,beta,sigma,x,t)+funcao3(alpha0,alpha1,lambda,beta,sigma,x,t))
  
}





#############################
#### Log-Log lambda model####
######### PVF frailty #######
#############################

risco_pvf=function(alpha0,alpha1,lambda,beta,sigma,gama,x,t){
  alpha=alpha0+alpha1*x
  
  aux=numeric()
  
  
  for(i in 1:length(t)){
    
    aux[i]=lambda*exp(-exp(alpha*t[i]+beta*x))/(1+(sigma/(1-gama))*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))^(1-gama)
    
  }
  
  return(aux)
  
}



sob_pvf=function(alpha0,alpha1,lambda,beta,sigma,gama,x,t){
  
  aux=numeric()
  
  for(i in 1:length(t)){
    
    aux[i]=exp(((1-gama)/(sigma*gama))*(1-(1+(sigma/(1-gama))*risco_int(alpha0,alpha1,lambda,beta,x,t[i]))^gama))
    
  }
  
  return(aux)
  
  
  
}





########################################
##Loglik function - Log-log PVF Model ##
########################################

funcao2_pvf=function(alpha0,alpha1,lambda,beta,sigma,gama1,x,t){
  gama=exp(gama1)/(1+exp(gama1))
  aux=numeric()
  aux=rep(0,0,length(t))
  
  for (i in 1:length(t))   aux[i]=ifelse(cens[i]==0,0,cens[i]*log(1+(sigma/(1-gama))*risco_int(alpha0,alpha1,lambda,beta,x[i],t[i])     ))
  return(sum(aux))  
  
}



funcao3_pvf=function(alpha0,alpha1,lambda,beta,sigma,gama1,x,t){
  gama=exp(gama1)/(1+exp(gama1))
  aux=numeric()
  for (i in 1:length(t))    aux[i]= ((1-gama)/(sigma*gama))*( 1-(1+sigma/(1-gama)*risco_int(alpha0,alpha1,lambda,beta,x[i],t[i]) )^gama )    
  return(sum(aux))  
  
}




log.like_pvf=function(alpha0,alpha1,lambda,beta,sigma,gama1){
  
  gama=exp(gama1)/(1+exp(gama1))
  alpha=alpha0+alpha1*x
  (-1)*( sum(cens*log(lambda)) -sum(cens*exp(alpha*t+x*beta)) - (1-gama)*funcao2_pvf(alpha0,alpha1,lambda,beta,sigma,gama1,x,t)+funcao3_pvf(alpha0,alpha1,lambda,beta,sigma,gama1,x,t))
  
}




risco_pvf=function(alpha,beta,gama,sigma,x,t){
  
  aux=exp(-exp(alpha*t+beta*x))/ (1+sigma/(1-gama)*risco_basal_ac(alpha,beta,x,t))^(1-gama)
  return(aux)
  
}


sob_pvf=function(alpha,beta,gama,sigma,x,t){
  
  aux=exp((1-gama)/(gama*sigma)*(1-(1+(sigma/(1-gama))*risco_basal_ac(alpha,beta,x,t))^gama)   )
  return(aux)
  
}



int=function(alpha,beta,x,t){
  
  for (i in 1:length(t))    aux[i]=risco_int(alpha,beta,x[i],t[i])
  return(sum(aux))  
}



int1=function(alpha,beta,gama,sigma,x,t,cens){
  
  aux=rep(0,0,length(t))
  
  for (i in 1:length(t)){
    aux[i]=ifelse(cens[i]==1,cens[i]*log(1+(sigma/(1-gama))*risco_int(alpha,beta,x[i],t[i])),0)
  }
  return(sum(aux))  
  
}


int2=function(alpha,beta,gama,sigma,x,t,cens){
  
  for (i in 1:length(t))    aux[i]=((1-gama)/(gama*sigma))*(1-(1+(sigma/(1-gama))*risco_int(alpha,beta,x[i],t[i]))^gama)
  return(sum(aux))  
  
}



log.like1=function(alpha,beta,gama,sigma){
  
  (-1)*(-sum(cens*exp(alpha*t+x*beta)) - 
          (1-gama)*int1(alpha,beta,gama,sigma,x,t,cens)+int2(alpha,beta,gama,sigma,x,t,cens)        )                        
  
  
}



