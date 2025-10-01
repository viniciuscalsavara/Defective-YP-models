##Simulation study: Asymptotic properties
## Study 2: General regression setting with one covariate linked in the a, b, psi and phi parameters with intercepts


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
library(msm)
source("general_YP_model.R")  
source("generate_dataset.R")


n_core<-parallel::detectCores()

cl <- makeCluster(n_core-2) # create a cluster with x cores
registerDoParallel(cl)

start.time <- Sys.time()


##start##

set.seed(10101)

#Parameter values - general DYP model 

a0=-0.226
a1=0.007

b0=2.617
b1=-3.9

psi0=-7.836
psi1=7.963

phi0=-4.062
phi1=3.102


p0=cure_yp(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z=0)
p1=cure_yp(a0,a1,b0,b1,psi0,psi1,phi0,phi1,z=1)

fixed=c(a0,a1,b0,b1,psi0,psi1,phi0,phi1,p0,p1)
fixed

n=c(200,400,600,800,1000,2000,5000,10000,20000) #sample size

B=1000 #Monte Carlo runs



for(i in 1:length(n)){
  
  cont=matrix(0,ncol=length(fixed),nrow=B)
  ic=matrix(nrow=1,ncol=length(fixed)*2)
  
  print(paste("n=",n[i]))
  
  
  result <- foreach (j = 1:B, .combine='cbind', 
                     .packages = c("survival","stats4","msm")) %dorng% {
                       
                       error=0
                       while(error==0){
                         
                         df=dataset_full(n[i],a0,a1,b0,b1,psi0,psi1,phi0,phi1)
                         attach(df,warn.conflicts = FALSE)

                         
                         v=try(mle(log.like, start=list(a0=a0,a1=a1,b0=b0,b1=b1,psi0=psi0,psi1=psi1,phi0=phi0,phi1=phi1),method=c("BFGS"),T))
                         
                       
                         
                         if(!inherits(v, "try-error")) error=1 else error=0
                         
                         if(error==1){
                           ep=sqrt(diag(vcov(v)))
                           
                           ep_p0=deltamethod(~((1+((exp(x5+0*x6))/(exp(x7+0*x8)))*( (1-exp( exp((x3+0*x4))/(x1+0*x2)))/(exp( exp(x3+0*x4)/(x1+0*x2))) ))^(-exp(x7+0*x8))),coef(v),vcov(v))
                           ep_p1=deltamethod(~((1+((exp(x5+1*x6))/(exp(x7+1*x8)))*( (1-exp( exp((x3+1*x4))/(x1+1*x2)))/(exp( exp(x3+1*x4)/(x1+1*x2))) ))^(-exp(x7+1*x8))),coef(v),vcov(v))
                           
                           ep=c(ep,ep_p0,ep_p1)
                           
                           if(any(is.na( c(ep)==TRUE) )) error=0 else error=1
                         }
                         
                       }
                       

                       
                       estimates=c(coef(v)[1:8])
                       
                       p0_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],estimates[6],estimates[7],estimates[8],z=0)
                       p1_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],estimates[6],estimates[7],estimates[8],z=1)
                       
                       estimates=c(estimates,p0_est,p1_est)
                       
                       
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
                       if(fixed[9]<=ic[20] & fixed[10]>=ic[19]) cont[j,10]=1 else cont[j,10]=0
                       
                       contador=c(cont[j,1:10])
                       c(estimates,bias,eqm,ep,contador)
                       
                     }
  
  
  
  result_simulation <- matrix(unlist(result), B, 50, byrow = TRUE)
  result_simulation
  apply(result_simulation,2,mean)
  
  
  summary_est=round(apply(result_simulation[,1:10],2,mean),3)
  summary_bias=round(apply(result_simulation[,11:20],2,mean),3)
  summary_reqm=round(sqrt(apply(result_simulation[,21:30],2,mean)),3)
  summary_sd_est=round(apply(result_simulation[,1:10],2,sd),3)
  summary_ep=round(apply(result_simulation[,31:40],2,mean),3)
  summary_pc=round(apply(result_simulation[,41:50],2,mean),3)
  
  summary=as.data.frame(cbind(fixed,summary_est,summary_bias,
                              summary_reqm,summary_sd_est,summary_ep,summary_pc))
  
  colnames(summary)=c("Fixed", "Estimated","Bias", "RMSE","SD", "SE","CP95%")
  rownames(summary)=c("a0","a1","b0", "b1","psi0","psi1","phi0","phi1","p0","p1")
  
  
  write.table(summary,file=paste("results_simulation_n_",n[i],".csv"))
  write.table(result_simulation,file=paste("estimates_results_simulation_n_",n[i],".csv"))
  
}



stopCluster(cl)

end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken
