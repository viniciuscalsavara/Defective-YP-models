
##Simulation study 4: testing the presence of long-term survivors
#Ha>0 (no long-term survivors) vs A: a<0 (existence of long-term survivors) .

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

source("function_YP_model.R") 
source("generate_dataset.R")


n_core<-parallel::detectCores()
cl <- makeCluster(n_core-2) # create a cluster with x cores
registerDoParallel(cl)

start.time <- Sys.time()

#########
##start##
#########


set.seed(10101)


##Scenario 1

#Parameter values

a=-0.005
b=0.189
psi=0.529
phi=-0.939
 
 
p0=cure_yp(a,b,psi,phi,z=0)
p1=cure_yp(a,b,psi,phi,z=1)

fixed=c(a,b,psi,phi,p0,p1)

n=c(200,400,600,800,1000,2000,5000) #sample size

B=1000 #Monte Carlo runs



for(i in 1:length(n)){

  cont=matrix(0,ncol=length(fixed),nrow=B)
  ic=matrix(nrow=1,ncol=length(fixed)*2)
  
  print(paste("n=",n[i]))
  
  
  result <- foreach (j = 1:B, .combine='cbind', 
                   .packages = c("survival","stats4","msm")) %dorng% {
  
  error=0
  while(error==0){
    
    df=dataset_v0_balanced(n[i],a,b,psi,phi)
    attach(df,warn.conflicts = FALSE)

    v=try(mle(log.like, start=list(a=a,b=b,psi=psi,phi=phi),method=c("BFGS"),T))
    v0=try(mle(log.like_gompertz_no_cure, start=list(a1=-12,b=b,psi=psi,phi=phi),method=c("BFGS"),T))
  
    
    if(!inherits(v, "try-error") && !inherits(v0, "try-error")){
      
      vc = try(vcov(v), silent = TRUE)
      
      if(!inherits(vc, "try-error")){
        ep = sqrt(diag(vc))
        
        ep_long_term = try(ep_cure(v), silent = TRUE)
        
        if(!inherits(ep_long_term, "try-error") && all(is.finite(c(ep, ep_long_term)))){
          
          ll_full = as.numeric(logLik(v))
          ll_null = as.numeric(logLik(v0))
          
          error = 1  # success → exit loop
        } else {
          error = 0
        }
        
      } else {
        error = 0
      }
      
    } else {
      error = 0
    }
    
  }
  
  
  LR  <- 2 * (ll_full - ll_null)
  pLR <- 0.5*(1-pchisq(LR, df = 1))
  
  lrt_sig <- as.integer(!is.na(pLR) && pLR < 0.05)
  
  long_term_0=est_cure(v)[1]
  long_term_1=est_cure(v)[2]
  
  
  ep=c(ep,ep_long_term=ep_cure(v))
  
  
estimates=c(coef(v)[1:4],long_term_0,long_term_1)
bias=estimates-fixed
eqm=(estimates-fixed)^2


#CI95%
ic[1:2]=estimates[1]+c(-1,1)*qnorm(0.975)*ep[1]
ic[3:4]=estimates[2]+c(-1,1)*qnorm(0.975)*ep[2]
ic[5:6]=estimates[3]+c(-1,1)*qnorm(0.975)*ep[3]
ic[7:8]=estimates[4]+c(-1,1)*qnorm(0.975)*ep[4]
ic[9:10]=estimates[5]+c(-1,1)*qnorm(0.975)*ep[5]
ic[11:12]=estimates[6]+c(-1,1)*qnorm(0.975)*ep[6]

#CP95%
if(fixed[1]<=ic[2] & fixed[1]>=ic[1]) cont[j,1]=1 else cont[j,1]=0
if(fixed[2]<=ic[4] & fixed[2]>=ic[3]) cont[j,2]=1 else cont[j,2]=0
if(fixed[3]<=ic[6] & fixed[3]>=ic[5]) cont[j,3]=1 else cont[j,3]=0
if(fixed[4]<=ic[8] & fixed[4]>=ic[7]) cont[j,4]=1 else cont[j,4]=0
if(fixed[5]<=ic[10] & fixed[5]>=ic[9]) cont[j,5]=1 else cont[j,5]=0
if(fixed[6]<=ic[12] & fixed[6]>=ic[11]) cont[j,6]=1 else cont[j,6]=0

contador=c(cont[j,1:6])
c(estimates,bias,eqm,ep,contador,lrt_sig)

}



result_simulation <- matrix(unlist(result), B, 31, byrow = TRUE)
result_simulation
apply(result_simulation,2,mean)

summary_est=round(apply(result_simulation[,1:6],2,mean),3)
summary_bias=round(apply(result_simulation[,7:12],2,mean),3)
summary_reqm=sqrt(round(apply(result_simulation[,13:18],2,mean),3))
summary_sd_est=round(apply(result_simulation[,1:6],2,sd),3)
summary_ep=round(apply(result_simulation[,19:24],2,mean),3)
summary_pc=round(apply(result_simulation[,25:30],2,mean),3)

summary_rejection_rate=mean(result_simulation[,31])

summary=as.data.frame(cbind(fixed,summary_est,summary_bias,
                            summary_reqm,summary_sd_est,summary_ep,summary_pc,summary_rejection_rate))

colnames(summary)=c("Fixed", "Estimated","Bias", "RMSE","SD", "SE","CP95%","Rejection rate (H0)")
rownames(summary)=c("alpha","beta","psi","phi","p0","p1")


write.table(summary,file=paste("results_simulation_hypothesis_testing_a_gompertz_n_",n[i],".csv"))
#write.table(result_simulation,file=paste("estimates_results_simulation_n_",n[i],".csv"))

}



stopCluster(cl)

end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken

