

####  Covariate in "a" parameter only

summary_dyp=function(v1_cova){
  
  criterion=numeric()
  
  estimates=c(coef(v1_cova)[1:length(coef(v1_cova))])
  
  ep=sqrt(diag(vcov(v1_cova)))
  
  p0_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],z=0)
  p1_est=cure_yp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],z=1)
  
  estimates[6:7]=c(p0_est,p1_est)
  estimates[8:9]=c(short_term=short_term_hyp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],z=1)[1],
                   long_term=short_term_hyp(estimates[1],estimates[2],estimates[3],estimates[4],estimates[5],z=1)[2])
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  
  ################################
  #####Standard error p0 e p1#####
  ################################
  
  ep_p0=deltamethod(~((1+((exp(0*x4))/(exp(0*x5)))*( (1-exp(x3/(x1+0*x2)))/(exp(x3/(x1+0*x2))) ))^(-exp(0*x5))),coef(v1_cova),vcov(v1_cova))
  ep_p1=deltamethod(~((1+((exp(1*x4))/(exp(1*x5)))*( (1-exp(x3/(x1+1*x2)))/(exp(x3/(x1+1*x2))) ))^(-exp(1*x5))),coef(v1_cova),vcov(v1_cova))
  
  ep[6:7]=c(ep_p0,ep_p1)
  
  
  ###############################################
  #####Standard error short and long-term HR#####
  ###############################################
  
  ep_short=deltamethod(~(exp(1*x4)),coef(v1_cova),vcov(v1_cova))
  ep_long=deltamethod(~(exp(1*x4+1*x5)/(exp(1*x4)+exp(x3/(x1+1*x2))*(exp(1*x5)-exp(1*x4)))),coef(v1_cova),vcov(v1_cova))
  
  ep[8:9]=c(ep_short,ep_long)
  
  
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  for(i in 1:length(estimates)) ic[i,]=estimates[i]+c(-1,1)*qnorm(0.975)*ep[i]
  
  
  ds.out=round(cbind(cbind(estimates),cbind(ep),(ic)),3)
  ds.out
  colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
  name=c("a0","a1","b","psi","phi", "p_0","p_1","short HR","long HR")
  rownames(ds.out)<-name
  
  criterion[1]=logLik(v1_cova)
  criterion[2]=AIC(v1_cova)
  
  ds.out1 = round(rbind(criterion[1],criterion[2]),3)
  rownames(ds.out1)<-c("LogLik","AIC")
  colnames(ds.out1)<-c("Criteria")
  
  print(ds.out)
  print(ds.out1)
}





####  Covariate in psi and phi only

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






summary_dyp_v2=function(v1_cova){
  
  criterion=numeric()
  
  estimates=c(coef(v1_cova)[1:length(coef(v1_cova))])
  
  ep=sqrt(diag(vcov(v1_cova)))
  
  ic=matrix(ncol=2,nrow=length(estimates))
  
  
  for(i in 1:length(estimates)) ic[i,]=estimates[i]+c(-1,1)*qnorm(0.975)*ep[i]
  
  
  ds.out=round(cbind(cbind(estimates),cbind(ep),(ic)),3)
  ds.out
  colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
  # name=c("a0","a1","a2", "b","psi1","psi2", "phi1","phi2")
  # rownames(ds.out)<-name
  
  criterion[1]=logLik(v1_cova)
  criterion[2]=AIC(v1_cova)
  
  ds.out1 = round(rbind(criterion[1],criterion[2]),3)
  rownames(ds.out1)<-c("LogLik","AIC")
  colnames(ds.out1)<-c("Criteria")
  
  print(ds.out)
  print(ds.out1)
}
##



