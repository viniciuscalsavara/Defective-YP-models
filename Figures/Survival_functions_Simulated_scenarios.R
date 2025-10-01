
#This R-code generates the simulated survival and hazard functions shown in Figure 1: Supplementary material


rm(list=ls(all=TRUE))
library(tidyverse)
library(janitor)
library(readxl)
require(utils)
require(stats4)
require(survival)
library(msm)

source("function_YP_model_v0.R")  ###Gompertz YP withou a and b covariates

set.seed(1011)

t1=seq(0,30,0.01)


##Figures - survival function


#pdf("survival_function_simulation_study_long_term_survivors.pdf",width = 12, height = 8)

op <- par(mfrow = c(2, 2), mar = c(5,4,1,1)+.1, bty = "n")


a0=-0.185; b0=0.189
psi0=0.529; phi0=-0.939

plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1),xlim=c(0,10), main="Scenario 1: a=-0.185, b=0.189, psi=0.529, phi=-0.939")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=2, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,2), col=1,lwd=2, cex=1.4,bty="n")



a0=-0.4; b0=0.3
psi0=3; phi0=-1

plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1),xlim=c(0,10), main="Scenario 2: a=-0.4, b=0.3, psi=3, phi=-1")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=3, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,3), col=1, lwd=2,bty="n",cex=1.4)


a0=-0.1; b0=0.1
psi0=0.5; phi0=0.5

plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1),xlim=c(0,10), main="Scenario 3: a=-0.1, b=0.1, psi=0.5, phi=0.5")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=4, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,4), col=1, lwd=2,bty="n",cex=1.4)




a0=-1; b0=1
psi0=0.7; phi0=0

plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1), xlim=c(0,10),main="Scenario 4: a=-1, b=1, psi=0.7, phi=0")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=5, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,5), col=1, lwd=2,bty="n",cex=1.4)

par(op)


#dev.off()



#pdf("survival_function_simulation_study_no_survivors.pdf",width = 12, height = 8)

op <- par(mfrow = c(2, 2), mar = c(5,4,1,1)+.1, bty = "n")

# 1) psi=-0.65, phi=-1
a0 <- 0.5; b0 <- 1; psi0 <- -0.65; phi0 <- 1
plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1),xlim=c(0,10), main="Scenario 5: a=0.5, b=1, psi=-0.65, phi=1")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=2, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,2), col=1,lwd=2, cex=1.4,bty="n")

# 2) psi=0.65, phi=1
a0 <- 0.5; b0 <- 1; psi0 <- 0.65; phi0 <- 1
plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1),xlim=c(0,10), main="Scenario 6: a=0.5, b=1, psi=0.65, phi=1")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=3, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,3), col=1, lwd=2,bty="n",cex=1.4)

# 3) a=0.1, b=0.1, psi=0.5, phi=0.5
a0 <- 0.1; b0 <- 0.1; psi0 <- 0.5; phi0 <- 0.5
plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1),xlim=c(0,10), main="Scenario 7: a=0.1, b=0.1, psi=0.5, phi=0.5")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=4, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,4), col=1, lwd=2,bty="n",cex=1.4)

# 4) psi=0.65, phi=0
a0 <- 0.5; b0 <- 1; psi0 <- 0.65; phi0 <- 0
plot(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=0), type="s", lwd=2, lty=1, col=1, cex.lab = 1.4, cex.axis = 1.4,
     xlab="Time", ylab="Survival function", ylim=c(0,1), xlim=c(0,10),main="Scenario 8: a=0.5, b=1, psi=0.65, phi=0")
lines(t1, syp(t1, a=a0,b=b0,psi=psi0,phi=phi0,z=1), type="s", lwd=2, lty=5, col=1)
legend("topright", c("x=0","x=1"), lty=c(1,5), col=1, lwd=2,bty="n",cex=1.4)

par(op)


#dev.off()






#Hazard functions



#pdf("hazard_function_curves_simulation_study_long_term_survivors.pdf",width = 12, height = 8)


S1_z0 <- hyp(t1, a = -0.185, b = 0.189, psi = 0.529, phi = -0.939, z = 0)
S1_z1 <- hyp(t1, a = -0.185, b = 0.189, psi = 0.529, phi = -0.939, z = 1)

S2_z0 <- hyp(t1, a = -0.4,   b = 0.3,   psi = 3,     phi = -1,     z = 0)
S2_z1 <- hyp(t1, a = -0.4,   b = 0.3,   psi = 3,     phi = -1,     z = 1)

S3_z0 <- hyp(t1, a = -0.1,   b = 0.1,   psi = 0.5,   phi = 0.5,    z = 0)
S3_z1 <- hyp(t1, a = -0.1,   b = 0.1,   psi = 0.5,   phi = 0.5,    z = 1)

S4_z0 <- hyp(t1, a = -1,     b = 1,     psi = 0.7,   phi = 0,      z = 0)
S4_z1 <- hyp(t1, a = -1,     b = 1,     psi = 0.7,   phi = 0,      z = 1)

ylim_all <- range(0, S1_z0, S1_z1, S2_z0, S2_z1, S3_z0, S3_z1, S4_z0, S4_z1, na.rm = TRUE)

op <- par(mfrow = c(2, 2), mar = c(5,4,1,1) + .1, bty = "n")

## 5) a=-0.185, b=0.189, psi=0.529, phi=-0.939
plot(t1, S1_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,0.5),
     main = "Scenario 1: a=-0.185, b=0.189, psi=0.529, phi=-0.939")
lines(t1, S1_z1, type = "s", lwd = 2, lty = 2, col = 1)
legend("topright", c("x=0", "x=1"), lty = c(1,2), col = 1, lwd = 2, cex = 1.2, bty = "n")

## 6) a=-0.4, b=0.3, psi=3, phi=-1
plot(t1, S2_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,2),
     main = "Scenario 2: a=-0.4, b=0.3, psi=3, phi=-1")
lines(t1, S2_z1, type = "s", lwd = 2, lty = 3, col = 1)
legend("topright", c("x=0", "x=1"), lty = c(1,3), col = 1, lwd = 2, cex = 1.2, bty = "n")

## 7) a=-0.1, b=0.1, psi=0.5, phi=0.5
plot(t1, S3_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,0.2),
     main = "Scenario 3: a=-0.1, b=0.1, psi=0.5, phi=0.5")
lines(t1, S3_z1, type = "s", lwd = 2, lty = 4, col = 1)
legend("topright", c("x=0", "x=1"), lty = c(1,4), col = 1, lwd = 2, cex = 1.2, bty = "n")

## 8) a=-1, b=1, psi=0.7, phi=0
plot(t1, S4_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,2),
     main = "Scenario 4: a=-1, b=1, psi=0.7, phi=0")
lines(t1, S4_z1, type = "s", lwd = 2, lty = 5, col = 1)
legend("topright", c("x=0", "x=1"), lty = c(1,5), col = 1, lwd = 2, cex = 1.2, bty = "n")

par(op)


#dev.off()






#pdf("hazard_function_curves_simulation_study_no_survivors.pdf",width = 12, height = 8)


H1_z0 <- hyp(t1, a = 0.5, b = 1,   psi = -0.65, phi = 1, z = 0)
H1_z1 <- hyp(t1, a = 0.5, b = 1,   psi = -0.65, phi = 1, z = 1)

H2_z0 <- hyp(t1, a = 0.5, b = 1,   psi =  0.65, phi = 1, z = 0)
H2_z1 <- hyp(t1, a = 0.5, b = 1,   psi =  0.65, phi = 1, z = 1)

H3_z0 <- hyp(t1, a = 0.1, b = 0.1, psi =  0.5,  phi = 0.5, z = 0)
H3_z1 <- hyp(t1, a = 0.1, b = 0.1, psi =  0.5,  phi = 0.5, z = 1)

H4_z0 <- hyp(t1, a = 0.5, b = 1,   psi =  0.65, phi = 0, z = 0)
H4_z1 <- hyp(t1, a = 0.5, b = 1,   psi =  0.65, phi = 0, z = 1)

ylim_all <- range(0, H1_z0, H1_z1, H2_z0, H2_z1, H3_z0, H3_z1, H4_z0, H4_z1, na.rm = TRUE)

op <- par(mfrow = c(2, 2), mar = c(5,4,1,1) + .1, bty = "n")

## Scenario 5 (antes: 1)
plot(t1, H1_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,150),
     main = "Scenario 5: a=0.5, b=1, psi=-0.65, phi=1")
lines(t1, H1_z1, type = "s", lwd = 2, lty = 2, col = 1)
legend("topleft", c("x=0","x=1"), lty = c(1,2), col = 1, lwd = 2, cex = 1.4, bty = "n")

## Scenario 6 (antes: 2)
plot(t1, H2_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,150),
     main = "Scenario 6: a=0.5, b=1, psi=0.65, phi=1")
lines(t1, H2_z1, type = "s", lwd = 2, lty = 3, col = 1)
legend("topleft", c("x=0","x=1"), lty = c(1,3), col = 1, lwd = 2, cex = 1.4, bty = "n")


plot(t1, H3_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,0.5),
     main = "Scenario 7: a=0.1, b=0.1, psi=0.5, phi=0.5")
lines(t1, H3_z1, type = "s", lwd = 2, lty = 4, col = 1)
legend("topleft", c("x=0","x=1"), lty = c(1,4), col = 1, lwd = 2, cex = 1.4, bty = "n")

## Scenario 8 (antes: 4)
plot(t1, H4_z0, type = "s", lwd = 2, lty = 1, col = 1, cex.lab = 1.4, cex.axis = 1.4,
     xlab = "Time", ylab = "Hazard function",
     xlim = c(0, 10), ylim = c(0,15),
     main = "Scenario 8: a=0.5, b=1, psi=0.65, phi=0")
lines(t1, H4_z1, type = "s", lwd = 2, lty = 5, col = 1)
legend("topleft", c("x=0","x=1"), lty = c(1,5), col = 1, lwd = 2, cex = 1.4, bty = "n")

par(op)

#dev.off()



