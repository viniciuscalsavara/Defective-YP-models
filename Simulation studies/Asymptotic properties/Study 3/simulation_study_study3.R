##Simulation study: Asymptotic properties
## Study 3 - DYP model with two covariates

rm(list=ls(all=TRUE))
library(tidyverse)
library(janitor)
library(readxl)
require(utils)
require(stats4)
require(survival)
library(foreach)
library(doParallel)
library(doRNG)

source("general_YP_multivariable_model.R")  
source("generate_dataset.R")


n_core<-parallel::detectCores()
cl <- makeCluster(n_core-2) # create a cluster with x cores
registerDoParallel(cl)

start.time <- Sys.time()


##start##

set.seed(10101)

#Parameter values

a0=-0.225
a1=-0.07
a2=0.01 

b0=2.496
b1=-1.018
b2=-0.112

psi0=-7.42
psi1=4.902
psi2=0.627

phi0=-3.931 
phi1=0.967
phi2=0.152


fixed=c(a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2)

n=c(200,400,600,800,1000,2000,5000,10000,20000,25000)  #Sample size

B=1000 #Monte Carlo runs




for(i in 1:length(n)){

  cont=matrix(0,ncol=length(fixed),nrow=B)
  ic=matrix(nrow=1,ncol=length(fixed)*2)
  
  print(paste("n=",n[i]))
  
  
  result <- foreach (j = 1:B, .combine='cbind', 
                   .packages = c("survival","stats4")) %dorng% {
  
  error=0
  while(error==0){
    
    df=dataset_2cov_all(n[i],a0,a1,a2,b0,b1,b2,psi0,psi1,psi2,phi0,phi1,phi2)
    attach(df,warn.conflicts = FALSE)
    km1 = survfit(Surv(t, delta) ~ z1,data=df)
  
    
    v=try(mle(log.like, start=list(a0=a0,a1=a1,a2=a2,b0=b0,b1=b1,b2=b2,psi0=psi0,psi1=psi1,psi2=psi2,phi0=phi0,phi1=phi1,phi2=phi2),method=c("BFGS"),T))
  
    
    if(!inherits(v, "try-error")) error=1 else error=0

    if(error==1){
      ep=sqrt(diag(vcov(v)))
      if(any(is.na( c(ep)==TRUE) )) error=0 else error=1
                }
    
              }
    



estimates=c(coef(v)[1:12])
bias=estimates-fixed
eqm=(estimates-fixed)^2


#CI95%
ic[1:2]=estimates[1]+c(-1,1)*qnorm(0.975)*ep[1]
ic[3:4]=estimates[2]+c(-1,1)*qnorm(0.975)*ep[2]
ic[5:6]=estimates[3]+c(-1,1)*qnorm(0.975)*ep[3]
ic[7:8]=estimates[4]+c(-1,1)*qnorm(0.975)*ep[4]
ic[9:10]=estimates[5]+c(-1,1)*qnorm(0.975)*ep[5]
ic[11:12]=estimates[6]+c(-1,1)*qnorm(0.975)*ep[6]
ic[13:14]=estimates[7]+c(-1,1)*qnorm(0.975)*ep[7]
ic[15:16]=estimates[8]+c(-1,1)*qnorm(0.975)*ep[8]
ic[17:18]=estimates[9]+c(-1,1)*qnorm(0.975)*ep[9]
ic[19:20]=estimates[10]+c(-1,1)*qnorm(0.975)*ep[10]
ic[21:22]=estimates[11]+c(-1,1)*qnorm(0.975)*ep[11]
ic[23:24]=estimates[12]+c(-1,1)*qnorm(0.975)*ep[12]

#CP95%
if(fixed[1]<=ic[2] & fixed[1]>=ic[1]) cont[j,1]=1 else cont[j,1]=0
if(fixed[2]<=ic[4] & fixed[2]>=ic[3]) cont[j,2]=1 else cont[j,2]=0
if(fixed[3]<=ic[6] & fixed[3]>=ic[5]) cont[j,3]=1 else cont[j,3]=0
if(fixed[4]<=ic[8] & fixed[4]>=ic[7]) cont[j,4]=1 else cont[j,4]=0
if(fixed[5]<=ic[10] & fixed[5]>=ic[9]) cont[j,5]=1 else cont[j,5]=0
if(fixed[6]<=ic[12] & fixed[6]>=ic[11]) cont[j,6]=1 else cont[j,6]=0
if(fixed[7]<=ic[14] & fixed[7]>=ic[13]) cont[j,7]=1 else cont[j,7]=0
if(fixed[8]<=ic[16] & fixed[8]>=ic[15]) cont[j,8]=1 else cont[j,8]=0
if(fixed[9]<=ic[18] & fixed[9]>=ic[17]) cont[j,9]=1 else cont[j,9]=0
if(fixed[10]<=ic[20] & fixed[10]>=ic[19]) cont[j,10]=1 else cont[j,10]=0
if(fixed[11]<=ic[22] & fixed[11]>=ic[21]) cont[j,11]=1 else cont[j,11]=0
if(fixed[12]<=ic[24] & fixed[12]>=ic[23]) cont[j,12]=1 else cont[j,12]=0
contador=c(cont[j,1:12])
c(estimates,bias,eqm,ep,contador)

}




result_simulation <- matrix(unlist(result), B, 60, byrow = TRUE)
result_simulation
apply(result_simulation,2,mean)

summary_est=round(apply(result_simulation[,1:12],2,mean),3)
summary_bias=round(apply(result_simulation[,13:24],2,mean),3)
summary_reqm=round(sqrt(apply(result_simulation[,25:36],2,mean)),3)
summary_sd_est=round(apply(result_simulation[,1:12],2,sd),3)
summary_ep=round(apply(result_simulation[,37:48],2,mean),3)
summary_pc=round(apply(result_simulation[,49:60],2,mean),3)

summary=as.data.frame(cbind(fixed,summary_est,summary_bias,
                            summary_reqm,summary_sd_est,summary_ep,summary_pc))

colnames(summary)=c("Fixed", "Estimated","Bias", "RMSE","SD", "SE","CP95%")
rownames(summary)=c("alpha0","alpha1","alpha2", "beta0","beta1","beta2","psi0","psi1","psi2","phi0", "phi1","phi2")


write.table(summary,file=paste("results_simulation_n_",n[i],".csv"))
write.table(result_simulation,file=paste("estimates_results_simulation_n_",n[i],".csv"))

}



stopCluster(cl)

end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken
