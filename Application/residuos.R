

#########################################################
##  Quantile - Residuals
#########################################################
RQ.res<-function(Spop,nrep=26007)
{
  nrep = 26007
  mqresid = NULL
  u = delta * (1 - Spop) + (1 - delta) * runif(length(t), 1 - Spop)
  qnorm(u)
}

#########################################################
## QQ plot - Quantile - Residuals
#########################################################
envelopeDS <- function(x){
  U	         <- x
  n	         <- length(x)
  d2s 	     <- sort(U)
  xq2 	     <- qnorm(ppoints(n))
  Xsim 	     <- matrix(0, 100, n)
  for(i in 1:100){
    u2       <- rnorm(n)
    Xsim[i,] <- u2
  }
  Xsim2      <- apply(Xsim, 1, sort)
  d21        <- matrix(0, n, 1)
  d22        <- matrix(0, n, 1)
  for(i in 1:n){
    d21[i]  <- quantile(Xsim2[i,], 0.025)
    d22[i]  <- quantile(Xsim2[i,], 0.975)
  }
  d2med      <- apply(Xsim2, 1, mean)
  fy         <- range(d2s, d21, d22)
  plot(xq2, d2s, xlab = quote("Theoretical quantile"),
       ylab = quote("Empirical quantile"), 
       pch = 20, ylim = fy)
  par(new = T)
  plot(xq2, d21, type = "l", ylim = fy, xlab = "", ylab = "")
  par(new = T)
  plot(xq2, d2med, type = "l", ylim = fy, xlab = "", ylab = "")
  par(new = T)
  plot(xq2, d22, type = "l", ylim = fy, xlab = "", ylab = "")
}




# 
# #------------------------------------------------------
# #usando
# #------------------------------------------------------
# rq=RQ.res(Spop1)
# xy.min=min(c(rq))
# xy.max=max(c(rq))
# 
# ks_test  <- ks.test(rq, "pnorm")
# ad_test  <- ad.test(rq)
# cvm_test <- cvm.test(rq)
# 
# 
# qqnorm(rq, pch = 20, main = " ", xlab = "N(0,1) quantiles",
#        ylab = "Normalized quantile residuals", cex.lab = 1,
#        cex.axis = 1.8, ylim = c(xy.min,xy.max),las=1)
# abline(0, 1, lty = 2, lwd = 2)
# ## gráfico de DS com envelope
# envelopeDS(rq)
