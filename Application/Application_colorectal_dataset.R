
###Title: The defective-Yang-Prentice model]{A novel approach for analyzing non-proportional hazards with long-term survivors: The defective-Yang-Prentice model
### Author: Vinicius F. Calsavara


### Application - Colorectal cancer dataset



rm(list=ls(all=TRUE))
library(tidyverse)
library(janitor)
library(readxl)
require(utils)
require(stats4)
require(survival)
library(msm)
library(survminer)
library(nortest)
library(survstan)
library(flexsurvcure)

source("function_summary.R") ## Summary measures from the fitted model
source("residuos.R")


set.seed(10101)


###########################
# load the cancer dataset #
###########################


###########################
### Colorrectal dataset ###
###########################

df <- read_excel("dataset_colorrectal_clean_10-12-23.xlsx") %>% 
  clean_names() 

dim(df)



df2<-df %>% filter(dtdiag < as.Date("2018-01-01 UTC") & time_years>0) %>%
  mutate(
    ecgrup=as.factor(ecgrup),
    cluster=drs,
    delta=status_cancer_specific,
    time=time_years,
    x1=quimio,
    x2=radio,
    x3=idade,
    x4=ifelse( (quimio==1 & radio==1),1,0)
  ) %>% filter(!(status_cancer_specific == 0 & time_years < 0.5)) %>% select(time,delta,x1,x2,x3,x4)

dim(df2)


attach(df2)

t=df2$time   #time
delta=df2$delta #failure indicator
z=ifelse(df2$x4==1,0,1) #covariate - group indicator


km<-survfit(Surv(t,delta)~1,data=df2)
plot(km)

## median follow-up ##

delta2=ifelse(delta==1,0,1)
km1<-survfit(Surv(t,delta2)~1)
plot(km1)

table(z,delta)





#################################
## Fitting the proposed models ##
#################################


# Cox regression model 

mod1<- coxph(Surv(time,delta) ~ x4,data=df2) 
summary(mod1)  
cph=cox.zph(mod1)
cph


#Schoenfeld residuals 

pdf("Schoenfeld_residuos_application.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(cph[1],lwd=2,ylab="Standardized Schoenfeld residuals",xlab="Time (years)",cex.main = 1.4,cex.axis=1,cex.lab=1.4)
#axis(1, at = c(0.17,0.52,0.97,1.5,2.3,3.4,), labels = seq(0, 10, by = ), cex.axis = 1.4)
dev.off()


#Estimated Kaplan-Meier curves

pdf("Kaplan_Meier_application_with_log_rank.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,delta)~z)
test_log_rank=survdiff(Surv(t, delta) ~ z)
plot(km, col=c(2,1),lty=c(2,1),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(2,1),bty="n")
text(5,0.05, c("log-rank test: p-value=0.8"),cex=1.1)
dev.off()








############################################
### Defective YP-Gompertz model: Model 1 ###
############################################

source("YP_model_1.R")

v=try(mle(log.like, start=list(a0=-0.3,a1=-0.2,b0=-0.5,b1=1.5,psi0=-1,psi1=-1,phi0=-1,phi1=-1),method=c("BFGS"),T))

summary_dyp_general(v)


#Estimated coefficients

a00=coef(v)[1]
a01=coef(v)[2]
b01=coef(v)[3]
b11=coef(v)[4]
psi0=coef(v)[5]
psi1=coef(v)[6]
phi0=coef(v)[7]
phi1=coef(v)[8]


##a(x=1)=a00=coef(v)[1] + a01=coef(v)[2]

a1=a00+a01
a1

#Standard error#

ep_a1=deltamethod(~(x1+x2),coef(v),vcov(v))
ep_a1


# 95%CI
ic_ep_a1=a1+c(-1,1)*qnorm(0.975)*ep_a1
ic_ep_a1




##short-term: HR(0) = hf(0|x: Yes) | hf(0|x: No) = exp(psi1+b1)

short_term=1/exp(psi1+b11)  #AS we inverted the category: 0: Yes and 1: No, the short-term is 1/exp(phi1+b1)
short_term

#Standard Error
ep_st=deltamethod(~1/exp(x6+x4),coef(v),vcov(v))
ep_st

#95%CI
ic_st=short_term+c(-1,1)*qnorm(0.975)*ep_st
round(ic_st,3)




#### long-term: HR(t)


t_value <- max(t) 

long_term=1/hrt(par=coef(v),t_value)
long_term


expr <- ~ 1/ ( (exp(x6 + x8 + x4 + x2 * t_value) * (exp(x5) + (exp(x7) - exp(x5)) * exp(-( (exp(x3+x4*0))/(x1+x2*0))*(exp((x1+x2*0)*t_value)-1)) )) / 
  (exp(x5 + x6) + (exp(x7 + x8) - exp(x5 + x6)) * exp(-( (exp(x3+x4*1))/(x1+x2*1))*(exp((x1+x2*1)*t_value)-1)) )   )

ep_long_term <- deltamethod(expr, coef(v),vcov(v))

long_term

#95%CI - long-term hazard ratio
ic_long_term=long_term+c(-1,1)*qnorm(0.975)*ep_long_term
round(ic_long_term,3)





### Plot HR (t) with point-wise confidence interval - Figure 6


expr_template <- ~ 1 / (
  (exp(x6 + x8 + x4 + x2 * t_value) * 
     (exp(x5) + (exp(x7) - exp(x5)) * exp(-((exp(x3 + x4 * 0))/(x1 + x2 * 0)) * (exp((x1 + x2 * 0) * t_value) - 1)))) / 
    (exp(x5 + x6) + (exp(x7 + x8) - exp(x5 + x6)) * 
       exp(-((exp(x3 + x4 * 1))/(x1 + x2 * 1)) * (exp((x1 + x2 * 1) * t_value) - 1))))



t_values <- seq(0, max(t), by = 0.005)
long_term_values <- numeric(length(t_values))
ic_lower <- numeric(length(t_values))
ic_upper <- numeric(length(t_values))

for (i in seq_along(t_values)) {
  t_value <- t_values[i]
  
  
  long_term <- 1 / hrt(coef(v), t_value)
  long_term_values[i] <- long_term
  
  
  expr <- eval(substitute(expr_template, list(t_value = t_value)))

  ep_long_term <- deltamethod(expr, coef(v), vcov(v))

  ic_long_term <- long_term + c(-1, 1) * qnorm(0.975) * ep_long_term
  ic_lower[i] <- ic_long_term[1]
  ic_upper[i] <- ic_long_term[2]
}



results_df <- data.frame(
  t = t_values,
  long_term = long_term_values,
  ic_lower = ic_lower,
  ic_upper = ic_upper
)


p<-ggplot(results_df, aes(x = t, y = long_term)) +
  geom_line(color = "black",linetype=1,size=1.2) +
  geom_ribbon(aes(ymin = ic_lower, ymax = ic_upper), alpha = 0.1) +
  labs(title = "",
       x = "Time (years)",
       y = "Hazard ratio")+
       #caption = "Pointwise CI(95%)") +
  scale_y_continuous(breaks = seq(0, 4.5, by = 0.5)) +
  theme_classic2(base_size = 18)

p

pdf("colorrectal_chemo_ratio_long_short_HR_pointwise_CI_full_model_ggplot.pdf", width = 8, height = 6)
print(p)
dev.off()

pdf("colorrectal_chemo_ratio_long_short_HR_pointwise_CI_full_model.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(results_df$t, results_df$long_term,
     col = 1, lwd = 3, type = "l",lty=1, ylim = c(0, 3), xlim = c(0, 22), ylab = "Hazard ratio", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
par(new=T)
points(results_df$t, results_df$ic_lower,col=1,lwd=2,lty=2,type="l")
points(results_df$t, results_df$ic_upper,col=1,lwd=2,lty=2,type="l")
legend("topleft",c("Estimated HR","Pointwise 95%CI"),title=c(""),lwd=3,col=c(1),lty=c(1,2),bty="n")
dev.off()





results_df$t[max(which(results_df$ic_lower>1))]  ##after this time, the HR=1.

pdf("colorrectal_chemo_ratio_long_short_HR_pointwise_CI_full_model_v2.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(results_df$t, results_df$long_term,
     col = 1, lwd = 3, type = "l",lty=1, ylim = c(0, 3), xlim = c(0, 22), ylab = "Hazard ratio", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
par(new=T)
points(results_df$t, results_df$ic_lower,col=1,lwd=2,lty=2,type="l")
points(results_df$t, results_df$ic_upper,col=1,lwd=2,lty=2,type="l")
abline(h=1,v=14.19,col="grey",lty=3)
dev.off()






#Estimated survival function - Fitted model and K-M curves - Figure 5

t1=seq(0,max(t),0.01)

pdf("survival_colorrectal_chemo_radio_full_model.pdf",width = 8, height = 6)

par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,delta)~z,data=df2)
plot(km, col=c(2,1),lty=c(1,1),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
par(new=T)
points(t1,syp(t1,a00,a01,b01,b11,psi0, psi1,phi0,phi1,z=0),col=2,lwd=3,lty=3,type="s",ylim=c(0,1),ylab="Survival function",xlab="Time")
points(t1,syp(t1,a00,a01,b01,b11,psi0,psi1,phi0,phi1,z=1),col=1,lwd=3,lty=2,type="s",ylim=c(0,1),ylab="Survival function",xlab="Time")

dev.off()



# Survival curves (intersect)

s0=syp(t1,a00,a01,b01,b11,psi0, psi1,phi0,phi1,z=0)
s1=syp(t1,a00,a01,b01,b11,psi0, psi1,phi0,phi1,z=1)

df_aux=cbind(t1,s0,s1)
index=max(which(s1<=s0))

#Time (t) at which S1(t)=S2(t)
df_aux[index,]




#Estimated hazard function - Figure 6


pdf("colorrectal_chemo_ratio_long_short_hazard_function_full_model.pdf",width = 8, height = 6)

par(mar=c(5,4,1,1)+.1)
short_term=short_term_hyp(a00,a01,b01,b11,psi0, psi1,phi0,phi1,t=max(t1))[1]
long_term=short_term_hyp(a00,a01,b01,b11,psi0, psi1,phi0,phi1,t=max(t1))[2]
hf0=hyp(t1, a00, a01, b01, b11, psi0, psi1,phi0,phi1, z = 0)
hf1=hyp(t1, a00, a01, b01, b11, psi0, psi1,phi0,phi1, z = 1)
hr=hf1/hf0
plot(t1, hf0,
     col = 1, lwd = 3, type = "l",lty=1, ylim = c(0, 0.35), xlim = c(0, 22), ylab = "Hazard function", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
par(new=T)
points(t1,hf1,col=1,lwd=3,lty=2,type="l")
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(1,1),lty=c(1,2),bty="n")

dev.off()





##Residual#


Spop1=syp(t,a00,a01,b01,b11,psi0, psi1,phi0,phi1,z)
rq=RQ.res(Spop1)

xy.min=min(c(rq))
xy.max=max(c(rq))

#normality test

ks_test  <- ks.test(rq, "pnorm")
ks_test
cvm_test <- cvm.test(rq)
cvm_test


## QQplot - Figure 7

pdf("colorrectal_chemo_ratio_qqplot.pdf",width = 8, height = 6)

qqnorm(rq, pch = 21, main = " ", xlab = "Theoretical quantile",
       ylab = "Normalized quantile residuals",
        las=1,xlim=c(-4,4),ylim=c(-4,4),cex.lab = 1.4, cex.axis = 1.4)
abline(0, 1, lty = 2, lwd = 2,col=2)

dev.off()









############################################
### Defective YP-Gompertz model: Model 2 ###
############################################

source("YP_model_2.R")


v=try(mle(log.like, start=list(a0=-0.3,a1=-0.2,b0=-1.5,b1=0.5,psi=-1,phi=0.5),method=c("BFGS"),T))
summary_dyp_a_b(v)



a00=coef(v)[1]
a01=coef(v)[2]
b01=coef(v)[3]
b11=coef(v)[4]
psi1=coef(v)[5]
phi1=coef(v)[6]

t1=seq(0,max(t),0.01)


# Estimated survival curves - Fitted model and K-M curve

pdf("survival_colorrectal_chemo_radio_covariates_intercept_a_and_b.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,delta)~z)
plot(km, col=c(2,1),lty=c(1,1),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
par(new=T)
points(t1,syp(t1,a00,a01,b01,b11,psi1,phi1,z=0),col=2,lwd=3,lty=3,type="s",ylim=c(0,1),ylab="Survival function",xlab="Time")
points(t1,syp(t1,a00,a01,b01,b11,psi1,phi1,z=1),col=1,lwd=3,lty=2,type="s",ylim=c(0,1),ylab="Survival function",xlab="Time")
dev.off()


#Hazard function

pdf("colorrectal_chemo_ratio_long_short_hazard_function_covariates_intercept_a_and_b.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
short_term=short_term_hyp(a00,a01,b01,b11, psi1,phi1,t=max(t1))[1]
long_term=short_term_hyp(a00,a01,b01,b11, psi1,phi1,t=max(t1))[2]
hf0=hyp(t1, a00, a01, b01, b11,  psi1,phi1, z = 0)
hf1=hyp(t1, a00, a01, b01, b11,  psi1,phi1, z = 1)
hr=hf1/hf0
plot(t1, hf0,
     col = 2, lwd = 3, type = "l",lty=3, ylim = c(0, 0.35), xlim = c(0, 22), ylab = "Hazard function", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
par(new=T)
points(t1,hf1,col=1,lwd=3,lty=2,type="l")
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
dev.off()


#Hazard ratio 

pdf("colorrectal_chemo_ratio_long_short_HR_covariates_intercept_a_and_b.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(t1,1/hr ,
     col = 2, lwd = 3, type = "l", lty=3,ylim = c(0, 4), xlim = c(0, 22), ylab = "Hazard ratio", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
#segments(x0 = 0, y0 = short_term, x1 = 22, y1 = short_term, col = 1, lwd = 1, lty = 3)
#segments(x0 = 0, y0 = long_term, x1 = 22, y1 = long_term, col = 1, lwd = 1, lty = 3)
#segments(x0 = 0, y0 = 1, x1 = 22, y1 = 1, col = 2, lwd = 1, lty = 2)
dev.off()








############################################
### Defective YP-Gompertz model: Model 3 ###
############################################

source("YP_model_3.R")

v=try(mle(log.like, start=list(a0=0.1,a1=0.1,b=0.1,psi=-0.5,phi=0),method=c("BFGS"),T))

summary_dyp_only_a(v)
AIC(v)

a01=coef(v)[1]
a11=coef(v)[2]
b1=coef(v)[3]
psi1=coef(v)[4]
phi1=coef(v)[5]

t1=seq(0,max(t),0.01)

#Estimated survival curves - Fitted model and K-M curves

setwd("Y:/Research/Yang and Prentice model - Defective/Application/Colorrectal")
pdf("survival_colorrectal_covariate_in_a_parameter_defective.pdf",width = 8, height = 6)

par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,delta)~z,data=df2)
plot(km, col=c(2,1),lty=c(1,1),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
points(t1,syp(t1,a01,a11,b1,psi1,phi1,z=0),col=2,lwd=2,type="l",ylim=c(0,1),ylab="Survival function",xlab="Time",lty=3)
points(t1,syp(t1,a01,a11,b1,psi1,phi1,z=1),col=1,lwd=2,type="l",ylim=c(0,1),ylab="Survival function",xlab="Time",lty=3)
dev.off()


# Estimated Hazard function

pdf("colorrectal_chemo_ratio_hazard_function_with_covariate_in_a.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
short_term=short_term_hyp(a01,a11,b1,psi1,phi1,z=1)[1]
long_term=short_term_hyp(a01,a11,b1,psi1,phi1,z=1)[2]
hf0=hyp(t1, a01,a11,b1,psi1,phi1, z = 0)
hf1=hyp(t1, a01,a11,b1,psi1,phi1, z = 1)
hr=hf1/hf0
plot(t1, hf0,
     col = 2, lwd = 3, type = "l",lty=3, ylim = c(0, 0.35), xlim = c(0, 22), ylab = "Hazard function", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
par(new=T)
points(t1,hf1,col=1,lwd=3,lty=2,type="l")
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
dev.off()


# Estimated Hazard ratio
pdf("colorrectal_long_short_HR_with_covariate_in_a.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(t1,1/hr ,
     col = 2, lwd = 3, type = "l", lty=3,ylim = c(0, 2), xlim = c(0, 22), ylab = "Hazard ratio", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
#segments(x0 = 0, y0 = short_term, x1 = 22, y1 = short_term, col = 1, lwd = 1, lty = 3)
#segments(x0 = 0, y0 = long_term, x1 = 22, y1 = long_term, col = 1, lwd = 1, lty = 3)
#segments(x0 = 0, y0 = 1, x1 = 22, y1 = 1, col = 2, lwd = 1, lty = 2)
dev.off()








############################################
### Defective YP-Gompertz model: Model 4 ###
############################################

source("YP_model_4.R")

v=try(mle(log.like, start=list(a=-0.1,b=1,psi=0.5,phi=-1),method=c("BFGS"),T))

summary_dyp_simple(v)
AIC(v)

a01=coef(v)[1]
b1=coef(v)[2]
psi1=coef(v)[3]
phi1=coef(v)[4]

t1=seq(0,max(t),0.01)

#Estimated survival function - Fitted model and K-M curves

setwd("Y:/Research/Yang and Prentice model - Defective/Application/Colorrectal")
pdf("survival_colorrectal_without_covariate_in_a_b.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,delta)~z,data=df2)
plot(km, col=c(2,1),lty=c(1,1),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
points(t1,syp(t1,a01,b1,psi1,phi1,z=0),col=2,lwd=2,type="l",ylim=c(0,1),ylab="Survival function",xlab="Time",lty=3)
points(t1,syp(t1,a01,b1,psi1,phi1,z=1),col=1,lwd=2,type="l",ylim=c(0,1),ylab="Survival function",xlab="Time",lty=3)
dev.off()




##hazard function

pdf("colorrectal_chemo_ratio_hazard_function_without_covariate_in_a_b.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
short_term=short_term_hyp(a01,b1,psi1,phi1,z=1)[1]
long_term=short_term_hyp(a01,b1,psi1,phi1,z=1)[2]
hf0=hyp(t1, a01,b1,psi1,phi1, z = 0)
hf1=hyp(t1, a01,b1,psi1,phi1, z = 1)
hr=hf1/hf0
plot(t1, hf0,
     col = 2, lwd = 3, type = "l",lty=3, ylim = c(0, 0.35), xlim = c(0, 22), ylab = "Hazard function", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
par(new=T)
points(t1,hf1,col=1,lwd=3,lty=2,type="l")
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(3,2),bty="n")
dev.off()

#Hazard ratio

pdf("colorrectal_long_short_HR_without_covariate_in_a_b.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(t1,1/hr ,
     col = 2, lwd = 3, type = "l", lty=3,ylim = c(0, 2), xlim = c(0, 22), ylab = "Hazard ratio", xlab = "Time (years)", 
     bty = "n", cex.lab = 1.4, cex.axis = 1.4, xaxt = "n")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
#segments(x0 = 0, y0 = short_term, x1 = 22, y1 = short_term, col = 1, lwd = 1, lty = 3)
#segments(x0 = 0, y0 = long_term, x1 = 22, y1 = long_term, col = 1, lwd = 1, lty = 3)
#segments(x0 = 0, y0 = 1, x1 = 22, y1 = 1, col = 2, lwd = 1, lty = 2)
dev.off()







# Alternative survival models - Section 6.1



t=df2$time   #time
delta=df2$delta #failure indicator
z=ifelse(df2$x4==1,0,1) #covariate - group indicator

df3=data.frame(t,delta,z)



##Yang and Prentice model - parametric approach##

fit1 <- ypreg(Surv(t,delta) ~ z, data = df3, baseline = "exponential")
summary(fit1)

fit2 <- ypreg(Surv(t,delta) ~ z, data = df3, baseline = "weibull")
summary(fit2)


fit3 <- ypreg(Surv(t,delta) ~ z, data = df3, baseline = "lognormal")
summary(fit3)

fit4 <- ypreg(Surv(t,delta) ~ z, data = df3, baseline = "loglogistic")
summary(fit4)


fit5 <- ypreg(Surv(t,delta) ~ z, data = df3, baseline = "gamma")
summary(fit5)

fit6 <- ypreg(Surv(t,delta) ~ z, data = df3, baseline = "ggstacy")
summary(fit7)



##Accelerated failure time (AFT)

fit <- aftreg(Surv(t,delta) ~ z, data = df3, baseline = "exp")
summary(fit)

fit <- aftreg(Surv(t,delta) ~ z, data = df3, baseline = "weibull")
summary(fit)

fit <- aftreg(Surv(t,delta) ~ z, data = df3, baseline = "lognorm")
summary(fit)

fit <- aftreg(Surv(t,delta) ~ z, data = df3, baseline = "loglogistic")
summary(fit)

fit <- aftreg(Surv(t,delta) ~ z, data = df3, baseline = "gamma")
summary(fit)

fit <- aftreg(Surv(t,delta) ~ z, data = df3, baseline = "ggprentice")
summary(fit)





#######################
# Mixture cure models #
#######################



fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=df3, link="logistic", dist="exp", mixture=T)
print(fit1)

par(mar=c(5,4,1,1)+.1)

#Estimated survival curves - Supplementary materials: Figure 9

pdf("survival_colorrectal_mixture_cure_model_exp.pdf",width = 8, height = 6)
plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
title("Mixture cure model: Exponential")
dev.off()




pdf("survival_colorrectal_mixture_cure_model_weibull.pdf",width = 8, height = 6)
fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=df3, link="logistic", dist="weibull", mixture=T,anc=list(scale=~as.factor(z)))
print(fit1)
plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
title("Mixture cure model: Weibull")
dev.off()


pdf("survival_colorrectal_mixture_cure_model_lnorm.pdf",width = 8, height = 6)
fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=df3, link="logistic", dist="lnorm", mixture=T)
print(fit1)
plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
title("Mixture cure model: Log-normal")
dev.off()



pdf("survival_colorrectal_mixture_cure_model_llogis.pdf",width = 8, height = 6)
fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=df3, link="logistic", dist="llogis", mixture=T,anc=list(scale=~as.factor(z)))
print(fit1)
plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
title("Mixture cure model: Log-logistic")
dev.off()


pdf("survival_colorrectal_mixture_cure_model_gamma.pdf",width = 8, height = 6)
fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=df3, link="logistic", dist="gamma", mixture=T)
print(fit1)
plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
title("Mixture cure model: Gamma")
dev.off()

pdf("survival_colorrectal_mixture_cure_model_gengamma.pdf",width = 8, height = 6)
fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=df3, link="logistic", dist="gengamma", mixture=T)
print(fit1)
plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
title("Mixture cure model: Gen-Gamma")
dev.off()






##############
# GTDL model #
##############

source("functions_gtdl.R")

df2<-df %>% filter(dtdiag < as.Date("2018-01-01 UTC") & time_years>0) %>%
  mutate(
    ecgrup=as.factor(ecgrup),
    cluster=drs,
    delta=status_cancer_specific,
    time=time_years,
    x1=quimio,
    x2=radio,
    x3=idade,
    x4=ifelse( (quimio==1 & radio==1),1,0)
  ) %>% filter(!(status_cancer_specific == 0 & time_years < 0.5)) %>% select(time,delta,x1,x2,x3,x4)


attach(df2)

t=df2$time   #time
cens=df2$delta #failure indicator
x=ifelse(df2$x4==1,0,1) #covariate - group indicator



#################################
###GTDL model - Standard model###
#################################

v_gtdl=try(mle(log.like_gtdl_cova, start=list(l=0.1,g0=0.1,g1=0.1,b1=-1),method=c("BFGS"),T));
summary_gtdl(v_gtdl)


##############################
###GTDL Gamma frailty model###
##############################

v_gamma=try(mle(log.like_cova, start=list(l=0.1,th1=-0.5,gama0=-0.1,gama1=0,b1=-1),method=c("BFGS"),T));
summary_gtdl_gamma(v_gamma)




#########################################
###GTDL Inverse Gaussian frailty model###
#########################################

v_iv=try(mle(log.like_inv, start=list(l=0.5,th=1,gama0=-1,gama1=0.5,b1=-1),method=c("CG"),T));
summary_gtdl_inv_gaus(v_iv)


############################
###GTDL PVF frailty model###
############################

v_pvf=try(mle(log.like_pvf, start=list(l=0.4,th1=0.2,gama0=-0.01,gama1=-0.5,b1=0.5,g=-0.2),method=c("CG"),T));
AIC(v_pvf)








#######################
## CLL frailty model ##
#######################

source("functions_cll_model.R")

#CLL Gamma model

v=try(mle(log.like_gama, start=list(alpha0=-0.5,alpha1=0.1,lambda=1,beta=1,sigma=0.2),method=c("L-BFGS-B"),T));
summary(v)


alpha0=coef(v)[1]
alpha1=coef(v)[2]
lambda=coef(v)[3]
beta=coef(v)[4]
sigma=coef(v)[5]



t1=seq(0,max(t),0.1)
par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,cens)~x,data=df2)
plot(km, col=c(1,2),lty=c(1,2),lwd=c(2),xlim=c(0,22), conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
legend("topright",c("No","Yes"),title=c("Chemo+Radio"),lwd=2,col=c(1,2),lty=c(1,3),bty="n")
par(new=T)
points(t1,sob_gama(alpha0,alpha1,lambda,beta,sigma,x=0,t1),col=1,lwd=2,type="l",ylim=c(0,1),ylab="Survival function",xlab="Time",lty=3)
points(t1,sob_gama(alpha0,alpha1,lambda,beta,sigma,x=1,t1),col=2,lwd=2,type="l",ylim=c(0,1),ylab="Survival function",xlab="Time",lty=3)





######################################
# CLL Inverse Gaussian frailty model #
######################################

v_ig=try(mle(log.like_ig, start=list(alpha0=1,alpha1=0,lambda=0.2,beta=-1,sigma=1),method=c("L-BFGS-B"),T));
summary(v_ig)
AIC(v_ig)



#########################
# CLL PVF frailty model #
#########################


v_pvf=try(mle(log.like_pvf, start=list(alpha0=-1,alpha1=-0.2,lambda=0.5,beta=-0.5,sigma=0.2,gama1=-3),method=c("BFGS"),T));
summary(v_pvf)
AIC(v_pvf)



#########################
## CLL no frailty term ##
#########################

v_cll=try(mle(log.like_extended_cll, start=list(alpha0=0,alpha1=0,lambda=1,beta=-0.5),method=c("L-BFGS-B"),T));
summary(v_cll)
AIC(v_cll)
