
#############
###Fun??es###
#############


library(msm)
library(foreign)
library(survival)
library(maxstat)
require(utils)
require(stats4)
require(survival)
library(survminer)
library(ggplot2)

##############################
###Inverse Gaussian Frailty###
##############################

###################
#Survival function#
###################


sob_inv=function(l,th,gama0,gama1,b1,t1,cov){

a=gama0+cov*gama1

sob=exp((1/th)*(1-(1+2*th*((l/a)*log( (1+exp(a*t1+cov*b1)) / (1+exp(cov*b1)) )))^(1/2)))
return(sob)

                                            }


sob_inv_plot=function(v1,cov){


l=coef(v1)[1]
th=coef(v1)[2]
gama0=coef(v1)[3]
gama1=coef(v1)[4]
b1=coef(v1)[5]


a=gama0+cov*gama1

sob=exp((1/th)*(1-(1+2*th*((l/a)*log( (1+exp(a*t1+cov*b1)) / (1+exp(cov*b1)) )))^(1/2)))
return(sob)

                                            }



####################
###Cured fraction###
####################

cura_inv=function(l,th,gama0,gama1,b1,cov){

a=gama0+cov*gama1

cura=exp((1/th)*(1-(1+2*th*l*log((1)/(1+exp(cov*b1)))/a)^(0.5)))
return(cura)
 
                                            }

#########################
###Likelihood function###
#########################

log.like_inv=function(l,th,gama0,gama1,b1){

#th=exp(th1)
a=gama0+x*gama1


(-1)*( log(l)*sum(cens)+sum(cens*x*b1)+ sum(a*t*cens) - sum(cens*log(1+exp(a*t+x*b1))) 

-0.5*sum(cens*log(1+(2*th*l/a)*log((1+exp(a*t+x*b1))/(1+exp(x*b1))))) 
+sum((1/th)*(1-(1+(2*th*l/a)*log((1+exp(a*t+x*b1))/(1+exp(x*b1))))^0.5)  )  )


                            			  }



#################
###PVF frailty###
#################

###################
#Survival function#
###################


sob_pvf=function(l,th1,gama0,gama1,b1,g,t1,cov){
th=exp(th1)
a=gama0+cov*gama1


sob=exp(((1-g)/(g*th))*(1-(1+(l*th)/(a*(1-g))*log((1+exp(a*t1+cov*b1))/(1+exp(cov*b1))))^g))
return(sob)

                                          }


sob_pvf_plot=function(v1,cov){

l=coef(v1)[1]
th1=coef(v1)[2]
gama0=coef(v1)[3]
gama1=coef(v1)[4]
b1=coef(v1)[5]
g=coef(v1)[6]

th=exp(th1)
a=gama0+cov*gama1


sob=exp(((1-g)/(g*th))*(1-(1+(l*th)/(a*(1-g))*log((1+exp(a*t1+cov*b1))/(1+exp(cov*b1))))^g))
return(sob)

                                          }

####################
###Cured fraction###
####################

cura_pvf=function(l,th1,gama0,gama1,b1,g,cov){

th=exp(th1)
a=gama0+cov*gama1

cura=exp((1-g)/(g*th)*(1-(1-(l*th)/(a*(1-g))*log(1+exp(cov*b1)))^g))
return(cura)
 
                                            }


#########################
###Likelihood function###
#########################

log.like_pvf=function(l,th1,gama0,gama1,b1,g){

th=exp(th1)
a=gama0+x*gama1
#g=exp(g1)/(1+exp(g1))
(-1)*( log(l)*sum(cens)+sum(cens*x*b1)+ sum(a*t*cens) - sum(cens*log(1+exp(a*t+x*b1))) 
+ sum(cens*(g-1)*log(1+((th*l)/(a*(1-g)))*log((1+exp(a*t+x*b1))/(1+exp(x*b1)))))
+sum(((1-g)/(g*th))*(1-(1+((l*th)/(a*(1-g)))*(log((1+exp(a*t+x*b1))/(1+exp(x*b1)))))^g))     )


                            			  }

##############################
###GTDL Gamma frailty model###
##############################


#########################
###Likelihood function###
#########################



log.like_cova=function(l,th1,gama0,gama1,b1){

th=exp(th1)
a=gama0+x*gama1

(-1)*( log(l)*sum(cens)+sum(cens*x*b1)+ sum(a*t*cens) - sum(cens*log(1+exp(a*t+x*b1))) -sum((cens+1/th)*(log(1+((th*l)/a)*log((1+exp(a*t+x*b1))/(1+exp(x*b1))))))  )

                                            }

#######################
###Survival function###
#######################


sg_cova=function(l,th,gama0,gama1,b1,t1,x){
a=gama0+x*gama1
aux=(1+((th*l)/a)*log((1+exp(a*t1+x*b1))/(1+exp(x*b1))))^(-1/th)
return(aux)

                          }



sg_gama_plot=function(v1,x){

l=coef(v1)[1]
th=exp(coef(v1)[2])
gama0=coef(v1)[3]
gama1=coef(v1)[4]
b1=coef(v1)[5]

a=gama0+x*gama1
aux=(1+((th*l)/a)*log((1+exp(a*t1+x*b1))/(1+exp(x*b1))))^(-1/th)
return(aux)

                          }



#####################
###Hazard function###
#####################


hg1=function(l,th,a0,a1,b1,t1,x){
a=a0+a1*x
aux=(l*exp(a*t1+x*b1))/((1+exp(a*t1+x*b1)*(1+((th*l)/a)*log((1+exp(a*t1+x*b1))/(1+exp(x*b1))))))
return(aux)

                          }





####################
###Cured fraction###
####################

p_cova=function(l,th,gama0,gama1,b1,x){

a=gama0+x*gama1
aux=(1+((l*th)/a)*log(1/(1+exp(x*b1))))^(-1/th)
return(aux)

                         		 }



###################
###GTDL standard###
###################


#########################
###Likelihood function###
#########################


log.like_gtdl_cova=function(l,g0,g1,b1){

a=g0+g1*x

(-1)*( log(l)*sum(cens)+sum(cens*x*b1)+ sum(a*t*cens) - sum(cens*log(1+exp(a*t+x*b1))) -sum((l/a)*log(1+exp(a*t+x*b1))) +sum((l/a)*log(1+exp(x*b1)))  )

                                       }


#######################
###Survival function###
#######################


sg_gtdl_cova=function(l,g0,g1,b1,t1,x){
a=g0+g1*x

aux=((1+exp(a*t1+x*b1) )/( 1+exp(x*b1) ))^(-l/a)
return(aux)

                      			    }



sg_gtdl_plot=function(v1,x){

l=coef(v1)[1]
g0=coef(v1)[2]
g1=coef(v1)[3]
b1=coef(v1)[4]

a=g0+g1*x

aux=((1+exp(a*t1+x*b1) )/( 1+exp(x*b1) ))^(-l/a)
return(aux)

                          }


#####################
###Hazard function###
#####################

hg_gtdl=function(l,a0,a1,b1,t1,x){

a=a0+a1*x
aux=(l*exp(a*t1+x*b1)/(1+exp(a*t1+x*b1)))
return(aux)

                       		    }


####################
###Cured fraction###
####################


p_gtdl=function(l,a,b1,x){

aux=(1+exp(x*b1))^(l/a)
return(aux)

                          }


##########################
###Plot - Models fitted###
##########################


graph=function(v_gamma,v_iv,v_pvf,v_gtdl){

par(mar=c(5,4,1,1)+.1)

t1=seq(0,max(t),0.25)

km<-survfit(Surv(t,cens)~cov,data=dados3)
plot(km, col=c(1,1),lty=c(1,2),lwd=c(2),xlim=c(0,20), conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
legend("bottomleft",c("No","Yes"),title=c("Surgery"),lwd=2,col=1,lty=c(1,2),bty="n")


s0_gtdl_inv=sob_inv_plot(v_iv,0)
s1_gtdl_inv=sob_inv_plot(v_iv,1)

s0_gtdl_pvf=sob_pvf_plot(v_pvf,0)
s1_gtdl_pvf=sob_pvf_plot(v_pvf,1)


gtdl_gamma0=sg_gama_plot(v_gamma,0)
gtdl_gamma1=sg_gama_plot(v_gamma,1)

gtdl_stan0=sg_gtdl_plot(v_gtdl,0)
gtdl_stan1=sg_gtdl_plot(v_gtdl,1)



par(new=T)

points(t1,s0_gtdl_pvf,type='l',bty="n",col=4,lwd=2,lty=2)
points(t1,s1_gtdl_pvf,type='l',bty="n",col=4,lwd=2,lty=2)

points(t1,s0_gtdl_inv,type='l',bty="n",col=5,lwd=2,lty=3)
points(t1,s1_gtdl_inv,type='l',bty="n",col=5,lwd=2,lty=3)

points(t1,gtdl_gamma0,type='l',bty="n",col=3,lwd=2,lty=4)
points(t1,gtdl_gamma1,type='l',bty="n",col=3,lwd=2,lty=4)

points(t1,gtdl_stan0,type='l',bty="n",col=2,lwd=2,lty=1)
points(t1,gtdl_stan1,type='l',bty="n",col=2,lwd=2,lty=1)

legend("topright",title=c("Model fitted"),c("GTDL","GTDL PVF frailty","GTDL Gamma frailty","GTDL Inverse Gaussian frailty"),
lwd=2,col=c(2,4,3,5),lty=c(1,2,4,3),bty="n")
 
								}



###########
##Summary##
###########


#######################
##GTDL standard model##
#######################

summary_gtdl=function(v1_cova){

criterion=numeric()

est_gtdl=c(coef(v1_cova)[1:4])
ic_gtdl=matrix(ncol=2,nrow=4)
ep_gtdl=sqrt(diag(vcov(v1_cova)))

p0=p_gtdl(est_gtdl[1],est_gtdl[2],est_gtdl[4],0)
p1=p_gtdl(est_gtdl[1],(est_gtdl[2]+est_gtdl[3]),est_gtdl[4],1)

est_gtdl[5:6]=c(p0,p1)

################################
#####Standard error p0 e p1#####
################################

ep_p0=deltamethod(~((1+exp(0*x4))^(x1/x2)),coef(v1_cova),vcov(v1_cova))
ep_p1=deltamethod(~((1+exp(1*x4))^(x1/(x2+x3))),coef(v1_cova),vcov(v1_cova))

ep_gtdl[5:6]=c(ep_p0,ep_p1)

ic_gtdl=matrix(ncol=2,nrow=6)

for(i in 1:6) ic_gtdl[i,]=est_gtdl[i]+c(-1,1)*qnorm(0.975)*ep_gtdl[i]


ds.out=round(cbind(cbind(est_gtdl),cbind(ep_gtdl),(ic_gtdl)),3)
ds.out
colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
name=c("lambda","alpha_0","alpha_1","beta_1","p_0","p_1")
rownames(ds.out)<-name

criterion[1]=logLik(v1_cova)
criterion[2]=AIC(v1_cova)

ds.out1 = round(rbind(criterion[1],criterion[2]),3)
rownames(ds.out1)<-c("LogLik","AIC")
colnames(ds.out1)<-c("Criteria")

print(ds.out)
print(ds.out1)
                               }






############################
##GTDL Inv. Gaussian model##
############################


summary_gtdl_inv_gaus=function(v1){


criterion=numeric()

l=coef(v1)[1]
th=coef(v1)[2]
gama0=coef(v1)[3]
gama1=coef(v1)[4]
b1=coef(v1)[5]


p0=cura_inv(l,th,gama0,gama1,b1,0)
p1=cura_inv(l,th,gama0,gama1,b1,1)

est=c(l,th,gama0,gama1,b1,p0,p1)

########################
#####Standard error#####
########################

ep_p0=deltamethod(~(exp((1/x2)*(1-(1+2*x2*x1*log(1/(1+exp(0*x5)))/(x3+0*x4))^0.5))),coef(v1),vcov(v1))
ep_p1=deltamethod(~(exp((1/x2)*(1-(1+2*x2*x1*log(1/(1+exp(x5)))/(x3+x4))^0.5))),coef(v1),vcov(v1))
ep_alphas=deltamethod (~(x3+x4), coef(v1),vcov(v1))


aux=sqrt(diag(vcov(v1)))
ep=numeric()

ep=c(aux,ep_p0,ep_p1)


ic=matrix(ncol=2,nrow=length(ep))
for(i in 1:length(ep)) ic[i,]=est[i]+c(-1,1)*qnorm(0.975)*ep[i]


ds.out=round(cbind(cbind(est),cbind(ep),(ic)),3)
ds.out
colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
name=c("lambda","theta","alpha_0","alpha_1","beta_1","p_0","p_1")
rownames(ds.out)<-name

criterion[1]=logLik(v1)
criterion[2]=AIC(v1)


ds.out1 = round(rbind(criterion[1],criterion[2]),3)
rownames(ds.out1)<-c("LogLik","AIC")
colnames(ds.out1)<-c("Criteria")

print(ds.out)
print(ds.out1)

			}






##########################
##GTDL PVF frailty model##
##########################


summary_gtdl_pvf=function(v1){

l=coef(v1)[1]
th1=coef(v1)[2]
gama0=coef(v1)[3]
gama1=coef(v1)[4]
b1=coef(v1)[5]
g=coef(v1)[6]


p0=cura_pvf(l,th1,gama0,gama1,b1,g,0)
p1=cura_pvf(l,th1,gama0,gama1,b1,g,1)

est=c(l,exp(th1),gama0,gama1,b1,g,p0,p1)

#######################################
#####Standard error theta, p0 e p1#####
#######################################

ep_th=deltamethod (~exp(x2), coef(v1),vcov(v1))
ep_p0=deltamethod(~(exp(((1-x6)/(exp(x2)*x6))*(1-(1-((x1*exp(x2))/((x3+0*x4)*(1-x6)))*(log(1+exp(0*x5))))^(x6)))),coef(v1),vcov(v1))
ep_p1=deltamethod(~(exp(((1-x6)/(exp(x2)*x6))*(1-(1-((x1*exp(x2))/((x3+1*x4)*(1-x6)))*(log(1+exp(1*x5))))^(x6)))),coef(v1),vcov(v1))
ep_alphas=deltamethod (~(x3+x4), coef(v1),vcov(v1))

aux=sqrt(diag(vcov(v1)))
ep=numeric()
ep[2]=ep_th

ep=c(aux[1],ep_th,aux[3:6],ep_p0,ep_p1)

ic=matrix(ncol=2,nrow=8)
for(i in 1:8) ic[i,]=est[i]+c(-1,1)*qnorm(0.975)*ep[i]


ds.out=round(cbind(cbind(est),cbind(ep),(ic)),3)
ds.out
colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
name=c("lambda","theta","alpha_0","alpha_1","beta_1","gama","p_0","p_1")
rownames(ds.out)<-name

criterion[1]=logLik(v1)
criterion[2]=AIC(v1)

ds.out1 = round(rbind(criterion[1],criterion[2]),3)
rownames(ds.out1)<-c("LogLik","AIC")
colnames(ds.out1)<-c("Criteria")

print(ds.out)
print(ds.out1)

                                   }







############################
##GTDL Gamma frailty model##
############################


summary_gtdl_gamma=function(v_cova){

criterion=numeric()

l=coef(v_cova)[1]
th=exp(coef(v_cova)[2])
gama0=coef(v_cova)[3]
gama1=coef(v_cova)[4]
b1=coef(v_cova)[5]

p0=p_cova(l,th,gama0,gama1,b1,0)  ###Cura no grupo 0###
p1=p_cova(l,th,gama0,gama1,b1,1)  ###Cura no grupo 1###

est=c(l,th,gama0,gama1,b1,p0,p1)

########################
#####Standard error#####
########################

ep_th=deltamethod (~exp(x2), coef(v_cova),vcov(v_cova))
ep_p0=deltamethod(~((1+((x1*exp(x2))/(x3+0*x4))*log(1/(1+exp(0*x5))))^(-1/exp(x2))),coef(v_cova),vcov(v_cova))
ep_p1=deltamethod(~((1+((x1*exp(x2))/(x3+x4))*log(1/(1+exp(x5))))^(-1/exp(x2))),coef(v_cova),vcov(v_cova))
ep_alphas=deltamethod (~(x3+x4), coef(v_cova),vcov(v_cova))


aux=sqrt(diag(vcov(v_cova)))
ep=numeric()
ep[2]=ep_th

ep=c(aux[1],ep_th,aux[3:5],ep_p0,ep_p1)

ic=matrix(ncol=2,nrow=7)
for(i in 1:7) ic[i,]=est[i]+c(-1,1)*qnorm(0.975)*ep[i]


ds.out=round(cbind(cbind(est),cbind(ep),(ic)),3)
ds.out
colnames(ds.out) <- c('Estimate', 'Std Error', 'IC lower','IC upper')
name=c("lambda","theta","alpha_0","alpha_1","beta_1","p_0","p_1")
rownames(ds.out)<-name

criterion[1]=logLik(v_cova)
criterion[2]=AIC(v_cova)


ds.out1 = round(rbind(criterion[1],criterion[2]),3)
rownames(ds.out1)<-c("LogLik","AIC")
colnames(ds.out1)<-c("Criteria")

print(ds.out)
print(ds.out1)
 
						}







