
#This R-code generates the survival and hazard functions shown in Figure 2

rm(list=ls(all=TRUE))
library(tidyverse)
library(janitor)
library(readxl)
require(utils)
require(stats4)
require(survival)
library(msm)
source("YP_model.R") 

set.seed(1011)



t1=seq(0,30,0.01)


#pdf("survival_function_example_without_covariate_a_b.pdf",width = 8, height = 6)

par(mar=c(5,4,1,1)+.1)

a0=-0.2; b0=0.5
psi0=2; phi0=-1

plot(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=1,lwd=2,lty=1,type="s",
     cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),ylab="Survival function",xlab="Time",bty="n")
par(new=T)
points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=1,lwd=2,lty=2,type="s",ylim=c(0,1))




a0=0.1; b0=0.1
psi0=1; phi0=-1

points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=2,lwd=2,lty=1,type="s",
     cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=2,lwd=2,lty=3,type="s",ylim=c(0,1))




a0=-0.0001; b0=0.5
psi0=-0.5; phi0=-0.5


points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=3,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=3,lwd=2,lty=4,type="s",ylim=c(0,1))




a0=-0.05; b0=0.05
psi0=1; phi0=0

points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=4,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=4,lwd=2,lty=5,type="s",ylim=c(0,1))


a0=-0.4; b0=5
psi0=-8; phi0=-1

points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=6,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,syp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=6,lwd=2,lty=6,type="s",ylim=c(0,1))




legend("topright", legend = c(expression("Group 1"["0"]), expression("Group 1"["1"]), expression("Group 2"["0"]), 
                              expression("Group 2"["1"]), expression("Group 3"["0"]), expression("Group 3"["1"]), 
                              expression("Group 4"["0"]), expression("Group 4"["1"]),
                              expression("Group 5"["0"]), expression("Group 5"["1"])),
       col = c(1, 1, 2, 2, 3, 3, 4, 4,6,6), lty = c(1, 2, 1, 3, 1, 4, 1, 5,1,6), lwd = 2, cex = 1, bty = "n")

#dev.off()








#pdf("hazard_function_example_without_covariate_a_b.pdf",width = 8, height = 6)

par(mar=c(5,4,1,1)+.1)

a0=-0.2; b0=0.5
psi0=2; phi0=-1

plot(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=1,lwd=2,lty=1,type="s",
     cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1.2),ylab="Hazard function",xlab="Time",bty="n")
par(new=T)
points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=1,lwd=2,lty=2,type="s",ylim=c(0,0.8))




a0=0.1; b0=0.1
psi0=1; phi0=-1

points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=2,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=2,lwd=2,lty=3,type="s")



a0=-0.0001; b0=0.5
psi0=-0.5; phi0=-0.5


points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=3,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=3,lwd=2,lty=4,type="s",ylim=c(0,1))




a0=-0.05; b0=0.05
psi0=1; phi0=0

points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=4,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=4,lwd=2,lty=5,type="s",ylim=c(0,1))




a0=-0.4; b0=5
psi0=-8; phi0=-1

points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=0),col=6,lwd=2,lty=1,type="s",
       cex.lab = 1.4, cex.axis = 1.4,ylim=c(0,1),bty="n")
par(new=T)
points(t1,hyp(t1, a=a0,  b=b0, psi=psi0 ,phi=phi0,z=1),col=6,lwd=2,lty=6,type="s",ylim=c(0,1))



legend("topright", legend = c(expression("Group 1"["0"]), expression("Group 1"["1"]), expression("Group 2"["0"]), 
                              expression("Group 2"["1"]), expression("Group 3"["0"]), expression("Group 3"["1"]), 
                              expression("Group 4"["0"]), expression("Group 4"["1"]),
                              expression("Group 5"["0"]), expression("Group 5"["1"])),
       col = c(1, 1, 2, 2, 3, 3, 4, 4,6,6), lty = c(1, 2, 1, 3, 1, 4, 1, 5,1, 6), lwd = 2, cex = 1, bty = "n")

#dev.off()



