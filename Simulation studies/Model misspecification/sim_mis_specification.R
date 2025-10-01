
##Simulation study (mis-specification): one covariate - binary covariate: 
## time-to-event follows a Weibull distribution 
## The parameter values were obtained from the estimated K-M curve (application) S(1) and S(20)
## Based on the S(1) and S(20), the shape and scale values were calculated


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
library(flexsurvcure)

source("generate_dataset_weibull.R")
source("function_YP_model.R")


###########
###Start###
###########



sample_size=c(200,400,600,800,1000) #Sample size
cov_rate=0.256  #Covariate (X=0 vs X=1, success probability from Bernoulli)

shape0=0.6561446 # Shape parameter (Weibull) - Group 0
scale0=20.17648  # Scale parameter (Weibull) - Group 0

shape1=0.4440656 # Shape parameter (Weibull) - Group 1
scale1=29.30458  # Scale parameter (Weibull) - Group 1





n_core<-parallel::detectCores()
cl <- makeCluster(n_core-8) # create a cluster with x cores
registerDoParallel(cl)

start.time <- Sys.time()


set.seed(101010)


B=1000 #monte Carlo runs


for (i in 1:length(sample_size)) {

  print(sample_size[i])

result <- foreach (j = 1:B, .combine='rbind', 
                   .packages = c("survival","stats4","msm","tidyverse","flexsurvcure")) %dorng% {
                     
                     
  error=0
                       while(error==0){
                         
                         data=df_weibull(sample_size[i],cov_rate,shape0,scale0,shape1,scale1)
                         attach(data,warn.conflicts = F)

                         v=try(mle(log.like, start=list(a0=-0.1,a1=-0.2,b0=1,b1=0.2,psi0=-2,psi1=2,phi0=-3,phi1=-0.5),method=c("BFGS"),T))
                         
                         if(!inherits(v, "try-error")) error=1 else error=0
                         
                   
                   }
                       
                       
                    
  
  #KM#
  km=survfit(Surv(t,delta)~z,data=data)
  
  times_of_interest=seq(0.01,min(max(data$t[data$z==0]),max(data$t[data$z==1])),0.05)
  
  
  #Weibull - estimated survival function
  
  suv_weibull_group0=1-pweibull(times_of_interest,shape0,scale0)
  suv_weibull_group1=1-pweibull(times_of_interest,shape1,scale1)
  
  #KM - Estimated survival 
  
  km_summary <- summary(km, times = times_of_interest, extend = TRUE)
  
  
  

  aic_dyp<-AIC(v)
  
  a00=coef(v)[1]
  a01=coef(v)[2]
  b01=coef(v)[3]
  b11=coef(v)[4]
  psi0=coef(v)[5]
  psi1=coef(v)[6]
  phi0=coef(v)[7]
  phi1=coef(v)[8]
  
  

  #Model - Estimated survival
  
  surv0=syp(times_of_interest,a00,a01,b01,b11,psi0, psi1,phi0,phi1,z=0)
  surv1=syp(times_of_interest,a00,a01,b01,b11,psi0, psi1,phi0,phi1,z=1)
  
  
  
  #Standard mixture model - Weibull
  
  fit1 <- flexsurvcure(Surv(t, delta)~as.factor(z), data=data, link="logistic", dist="weibullPH", 
                       mixture=TRUE,anc=list(scale=~as.factor(z)))
  aic_mixture_model<- fit1$AIC
  
  # Estimated survival function of Weibull mixture model#
  
  surv_fit1<-summary(fit1, t=c(times_of_interest), type="survival", tidy=T)
  surv0_fit1<- surv_fit1$est[surv_fit1$`as.factor(z)`==0]
  surv1_fit1<- surv_fit1$est[surv_fit1$`as.factor(z)`==1]
  
  
  
  
  results_surv <- data.frame(
    time = km_summary$time,
    group = rep(0:1, each = length(times_of_interest)), # Grupos z=0 e z=1
    
    survival_km = km_summary$surv,
    survival_weibull_model = c(suv_weibull_group0,suv_weibull_group1),
    survival_model = c(surv0,surv1),
    survival_mixture_model = c(surv0_fit1,surv1_fit1)
  )
  
  results_surv<- results_surv %>%
    mutate(
      
           
           #MSE compared to the KM-curve
           
           mse=(survival_km-survival_model)^2,
           mse_mixture=(survival_km-survival_mixture_model)^2,
           

           ##Difference compared to the KM-curve
           
           difference_km=survival_km-survival_model,
           difference_mixture_km=survival_km-survival_mixture_model,           
           
           
           #MSE compared to the Weibull distribution
           
           mse_weibull=(survival_weibull_model-survival_model)^2,
           mse_mixture_weibull=(survival_weibull_model-survival_mixture_model)^2,
           

           ##Difference compared to the Weibull distribution
           
           difference_weibull=survival_weibull_model-survival_model,
           difference_mixture_weibull=survival_weibull_model-survival_mixture_model,
           
           
           )
  
  
  summary_results <- results_surv %>%
    group_by(group) %>%
    summarise(
      mean_difference_km = mean(difference_km, na.rm = TRUE),
      mean_difference_weibull = mean(difference_weibull, na.rm = TRUE),
      
      mean_difference_mixture_km = mean(difference_mixture_km, na.rm = TRUE),
      mean_difference_mixture_weibull = mean(difference_mixture_weibull, na.rm = TRUE),
      
      
      mean_mse_km = mean(mse, na.rm = TRUE),
      mean_mse_km_mixture = mean(mse_mixture, na.rm = TRUE),
      
      mean_mse_weibull = mean(mse_weibull, na.rm = TRUE),
      mean_mse_weibull_mixture = mean(mse_mixture_weibull, na.rm = TRUE),
    )
  
  
  
  overall_summary <- results_surv %>%
    summarise(
      mean_difference_km = mean(difference_km, na.rm = TRUE),
      mean_difference_weibull = mean(difference_weibull, na.rm = TRUE),
      
      mean_difference_mixture_km = mean(difference_mixture_km, na.rm = TRUE),
      mean_difference_mixture_weibull = mean(difference_mixture_weibull, na.rm = TRUE),
      
      
      mean_mse_km = mean(mse, na.rm = TRUE),
      mean_mse_km_mixture = mean(mse_mixture, na.rm = TRUE),
      
      mean_mse_weibull = mean(mse_weibull, na.rm = TRUE),
      mean_mse_weibull_mixture = mean(mse_mixture_weibull, na.rm = TRUE),
    ) %>%
    mutate(group = "Overall") 
  
  
  aic_best=ifelse(aic_dyp<aic_mixture_model,1,0)
  
  
  ###RMSE - Root mean square error - each group and overall
  
  c(sqrt(summary_results$mean_mse_km),sqrt(overall_summary$mean_mse_km),
    sqrt(summary_results$mean_mse_km_mixture),sqrt(overall_summary$mean_mse_km_mixture),
    sqrt(summary_results$mean_mse_weibull),sqrt(overall_summary$mean_mse_weibull),
    sqrt(summary_results$mean_mse_weibull_mixture),sqrt(overall_summary$mean_mse_weibull_mixture),
    aic_dyp,aic_mixture_model,aic_best)  
  
  
                   }



results_df <- as.data.frame(result)

colnames(results_df) <- c("RMSE_Group0_km", "RMSE_Group1_km", "RMSE_Overall_km",
                          "RMSE_Group0_mixture_km", "RMSE_Group1_mixture_km", "RMSE_Overall_mixture_km",
                          "RMSE_Group0_weibull", "RMSE_Group1_weibull", "RMSE_Overall_weibull",
                          "RMSE_Group0_weibull_mixture", "RMSE_Group1_weibull_mixture", "RMSE_Overall_weibull_mixture",
                          "AIC_DYP","AIC_mixture_model","Best_model_DYP")

summary_est=round(apply(results_df,2,mean),3)


write.table(results_df,file=paste("data_frame_simulation_mis_specification_n_",sample_size[i],".csv"))
write.table(summary_est,file=paste("results_simulation_mis_specification_n_",sample_size[i],".csv"))


print(summary_est)

}







stopCluster(cl)

end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken








#################################################################################
### After run the simulation studies, run the R-code below to obtain the plots
#################################################################################

df1<-read_excel("results_mis_specification_complete.xlsx")

df2<-df1 %>% filter(grepl("RMSE_",Metric)) %>%
  mutate(
    
    Group = case_when(
      grepl("Group0", Group) ~ "Exposed group",
      grepl("Group1", Group) ~ "Unexposed group",
      grepl("Overall", Group) ~ "Both groups"
    ),
    Model = case_when(
      grepl("Mixture model", Model) ~ "Mixture cure",
      grepl("DYP model", Model) ~ "DYP"
    )
  )






df_long<- df2 %>% filter(grepl("KM",Method)) %>%
  mutate(
    SE_rmse  = SD_rmse / sqrt(1000),                     
    crit     = qnorm(0.975),                        
    CI_low   = Mean_rmse - crit * SE_rmse,
    CI_high  = Mean_rmse + crit * SE_rmse
  )


p1 <- ggplot(df_long, aes(x = n, y = Mean_rmse, color = Model, shape = Model)) +
  geom_point(position = position_dodge(width = 30), size = 2) +
  geom_line(aes(group = Model), size = 0.8) +
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high),
    width = 0.2, size = 0.8, alpha = 0.6,
    position = position_dodge(width = 30)
  ) +
  facet_wrap(~ Group, nrow = 1) +
  labs(
    title = "Kaplan–Meier",
    x = "Sample Size (n)",
    y = "RMSE",
    color = "Model",
    shape = "Model"
  ) +
  scale_color_manual(values = c("DYP" = "#F8766D", "Mixture cure" = "#00BFC4")) +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    legend.position = "bottom"
  ) +
  scale_x_continuous(breaks = c(200, 400, 600, 800, 1000)) +
  scale_y_continuous(limits = c(0.01, 0.035), breaks = seq(0.01, 0.03, 0.01))

p1


ggsave(file = "RMSE_mis_spceficication_reference_KM_95CI.pdf", width = 16, height = 8,dpi=300,bg="white")






df_long<- df2 %>% filter(grepl("Weibull",Method))%>%
  mutate(
    SE_rmse  = SD_rmse / sqrt(1000),                     
    crit     = qnorm(0.975),                        
    CI_low   = Mean_rmse - crit * SE_rmse,
    CI_high  = Mean_rmse + crit * SE_rmse
  )

p2 <- ggplot(df_long, aes(x = n, y = Mean_rmse, color = Model, shape = Model)) +
  geom_point(position = position_dodge(width=30), size = 3) +  # Adicionar jitter nos pontos
  geom_line(aes(group = Model), size = 0.8) +  # Linhas conectando os pontos
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), 
                width = 0.2, size = 0.8, alpha = 0.6,
                position = position_dodge(width=30)) +  # Jitter para as barras de erro
  facet_wrap(~ Group, nrow = 1) +
  labs(
    title = "Weibull",
    x = "Sample Size (n)",
    y = "RMSE",
    color = "Model",
    shape = "Model"
  ) +
  scale_color_manual(values = c("DYP" = "#F8766D", "Mixture cure" = "#00BFC4")) +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    legend.position = "bottom"
    
  )+scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits = c(0.015,0.08), breaks = seq(0.015,0.08,0.01))

p2


ggsave(file = "RMSE_mis_spceficication_reference_Weibul_95CI.pdf", width = 16, height = 8,dpi=300,bg="white")






plot <- ggpubr::ggarrange(p2+theme(axis.title.x = element_blank()),
                          #p1 +theme(strip.text = element_blank()),
                          p1 +theme(),
                          ncol = 1,nrow=2, align = "hv",
                          #labels = "AUTO",
                          #labels = c("K-M","Weibull distribution"),
                          common.legend = TRUE,
                          legend = "bottom")
plot



ggsave(file = "RMSE_mis_specification_95CI.png", width = 12, height = 11,dpi=300,bg="white")




