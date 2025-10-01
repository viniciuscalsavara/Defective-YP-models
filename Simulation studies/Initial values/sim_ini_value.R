
##Simulation study: Effect of initial values on parameter estimates 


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



start.time <- Sys.time()


##start##

set.seed(10101)


##Scenario 1
#Parameter values
a=-0.185
b=0.189
psi=0.529
phi=-0.939


p0=cure_yp(a,b,psi,phi,z=0)
p1=cure_yp(a,b,psi,phi,z=1)


##Scenario 5: without long-term survivors
 # a=0.5
 # b=1
 # psi=-0.65
 # phi=1
 
fixed=c(a,b,psi,phi)

n=c(200,400,600,800,1000) #Sample size



fixed_a=c(-5,-4,-3,-2,-1,-0.5,-0.2,-0.1)
fixed_b=c(0.1,0.5,1,2,3,4)
fixed_psi=c(-2,-1,-0.5,0.5,1,2)
fixed_phi=c(-2,-1,-0.5,0.5,1,2)


estimates=matrix(ncol=6,nrow=length(fixed_a)*length(fixed_b)*length(fixed_psi)*length(fixed_phi))

for(i in 1:length(n)){

  print(paste("n=",n[i]))
  
  ## Estimated parameters based on the initial value - (true parameter values)
  
  error=0
  while(error==0){
    
    df=dataset_v0(n[i],a,b,psi,phi)
    attach(df,warn.conflicts = FALSE)
    
    v=try(mle(log.like, start=list(a=a,b=b,psi=psi,phi=phi),method=c("BFGS"),T))
    
    if(!inherits(v, "try-error")) error=1 else error=0
    
    if(error==1){
      ep=sqrt(diag(vcov(v)))
      ep_long_term=ep_cure(v)
      if(any(is.na( c(ep,ep_long_term)==TRUE) )) error=0 else error=1
    }
    
  }
  
  
  long_term_0=est_cure(v)[1]
  long_term_1=est_cure(v)[2]
  
  
  estimates_initial=c(coef(v)[1:4],long_term_0,long_term_1)
  
  index=0
  
  for (j in 1:length(fixed_a)) {
    for (k in 1:length(fixed_b)) {
      for (l in 1:length(fixed_psi)) {
        for (m in 1:length(fixed_phi)) {
          
          index <- index + 1
          print(c(n[i],fixed_a[j], fixed_b[k], fixed_psi[l], fixed_phi[m]))
          
          
          v1 <- try(mle(log.like, 
                        start = list(a = fixed_a[j], b = fixed_b[k], psi = fixed_psi[l], phi = fixed_phi[m]), 
                        method = c("BFGS"), 
                        T), 
                    silent = TRUE)
          
          
          if (inherits(v1, "try-error")) {
            message("Error")
            next
          }
          
          
          long_term_0 <- est_cure(v1)[1]
          long_term_1 <- est_cure(v1)[2]
          estimates[index,] <- c(coef(v1)[1:4], long_term_0, long_term_1)
          
          
          
        }
      }
    }
  }
  



results=as.data.frame(estimates)
colnames(results)=c("a", "b","psi", "phi","p0","p1")


results<- results %>% 
  mutate(error_a=abs(a-estimates_initial[1])/abs(estimates_initial[1]),
         error_b=abs(b-estimates_initial[2])/abs(estimates_initial[2]),
         error_psi=abs(psi-estimates_initial[3])/abs(estimates_initial[3]),
         error_phi=abs(phi-estimates_initial[4])/abs(estimates_initial[4]),
         error_p0=abs(p0-estimates_initial[5])/abs(estimates_initial[5]),
         error_p1=abs(p1-estimates_initial[6])/abs(estimates_initial[6]),
         
         error_abs_a=abs(a-estimates_initial[1]),
         error_abs_b=abs(b-estimates_initial[2]),
         error_abs_psi=abs(psi-estimates_initial[3]),
         error_abs_phi=abs(phi-estimates_initial[4])
)




error_rates <- c(0.001,0.002,0.005,seq(0.01,0.1,0.01))


proportions <- lapply(error_rates, function(rate) {
  results %>%
    summarise(
      error_rate = rate,
      prop_error_a = mean(error_a < rate, na.rm = TRUE),
      prop_error_b = mean(error_b < rate, na.rm = TRUE),
      prop_error_psi = mean(error_psi < rate, na.rm = TRUE),
      prop_error_phi = mean(error_phi < rate, na.rm = TRUE),
      
      
      prop_error_abs_a = mean(error_abs_a < rate, na.rm = TRUE),
      prop_error_abs_b = mean(error_abs_b < rate, na.rm = TRUE),
      prop_error_abs_psi = mean(error_abs_psi < rate, na.rm = TRUE),
      prop_error_abs_phi = mean(error_abs_phi < rate, na.rm = TRUE)
    )
}) %>%
  bind_rows()

proportions

write.table(results,file=paste("results_simulation_initial_values_n_",n[i],".csv"))
write.table(proportions,file=paste("observed_proportions_initial_value_n_",n[i],".csv"))


}



end.time <- Sys.time()
time.taken <- round(end.time - start.time,2)
time.taken










################################################
#Run the R-code below after obtain all results #
################################################
##### Create a dataset with all the results ####
################################################


df1<-read_excel("results_initial_values_summarized.xlsx")%>% filter(Study=="Scenario 1")

df2<-df1 %>% filter(error_rate==0.005)

df_long <- df2 %>%
  pivot_longer(
    cols = starts_with("prop_error_abs_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_abs_a" = "a",
                            "prop_error_abs_b" = "b",
                            "prop_error_abs_psi" = "psi",
                            "prop_error_abs_phi" = "phi"))



p1<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 3,position=position_jitter(h=0,w=20)) +
  labs(
    title = "Maximum absolute error=0.005",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p1


ggsave(file = "initial_values_plots_absolute_error_005.pdf", width = 8, height = 8,dpi=300,bg="white")







df2<-df1 %>% filter(error_rate==0.01)


df_long <- df2 %>%
  pivot_longer(
    cols = starts_with("prop_error_abs_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_abs_a" = "a",
                            "prop_error_abs_b" = "b",
                            "prop_error_abs_psi" = "psi",
                            "prop_error_abs_phi" = "phi"))



p2<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 3,position=position_jitter(h=0,w=20)) +
  labs(
    title = "Maximum absolute error=0.01",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p2


ggsave(file = "initial_values_plots_absolute_error_01.pdf", width = 8, height = 8,dpi=300,bg="white")




df2<-df1 %>% filter(error_rate==0.05)

df_long <- df2 %>%
  pivot_longer(
    cols = starts_with("prop_error_abs_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_abs_a" = "a",
                            "prop_error_abs_b" = "b",
                            "prop_error_abs_psi" = "psi",
                            "prop_error_abs_phi" = "phi"))


p3<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 3,position=position_jitter(h=0,w=20)) +
  labs(
    title = "Maximum absolute error=0.05",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p3

ggsave(file = "initial_values_plots_absolute_error_05.pdf", width = 8, height = 8,dpi=300,bg="white")







##################
###Relative error#
##################



df2<-df1 %>% filter(error_rate==0.001)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p1<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 0.1%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0,1),breaks=c(0,0.1,0.2,0.5,0.7,.8,0.85,.9,.95,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p1


ggsave(file = "initial_values_plots_relative_error_001.pdf", width = 8, height = 8,dpi=300,bg="white")





df2<-df1 %>% filter(error_rate==0.005)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p2<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 0.5%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0,1),breaks=c(0,0.1,0.2,0.5,0.7,.8,0.85,.9,.95,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p2


ggsave(file = "initial_values_plots_relative_error_005.pdf", width = 8, height = 8,dpi=300,bg="white")





df2<-df1 %>% filter(error_rate==0.01)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p3<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 1%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0,1),breaks=c(0,0.1,0.2,0.5,0.7,.8,0.85,.9,.95,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p3


ggsave(file = "initial_values_plots_relative_error_01.pdf", width = 8, height = 8,dpi=300,bg="white")

       
      


df2<-df1 %>% filter(error_rate==0.02)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p4<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 2%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0,1),breaks=c(0,0.1,0.2,0.5,0.7,.8,0.85,.9,.95,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p4


ggsave(file = "initial_values_plots_relative_error_02.pdf", width = 8, height = 8,dpi=300,bg="white")




df2<-df1 %>% filter(error_rate==0.05)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p5<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 5%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
#  scale_y_log10()
  scale_y_continuous(limits=c(0,1),breaks=c(0,0.1,0.2,0.5,0.7,.8,0.85,.9,.95,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p5


ggsave(file = "initial_values_plots_relative_error_05.pdf", width = 8, height = 8,dpi=300,bg="white")




df2<-df1 %>% filter(error_rate==0.1)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p6<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 10%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  #  scale_y_log10()
  scale_y_continuous(limits=c(0.8,1),breaks=c(0.8,0.85,.9,.95,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p6


ggsave(file = "initial_values_plots_relative_error_1.pdf", width = 8, height = 8,dpi=300,bg="white")




plot <- ggpubr::ggarrange(p1+theme(axis.title.x = element_blank()),
                          p2 +theme(axis.title.y = element_blank(),
                                    axis.title.x = element_blank()),
                          p3,
                          p5 + theme(axis.title.y = element_blank()),
                          ncol = 2,nrow=2, align = "hv",
                          #labels = "AUTO",
                          common.legend = TRUE,
                          legend = "bottom")
plot

ggsave(file = "initial_values_plots_relative_error_scenario1.pdf", width = 12, height = 10,dpi=300,bg="white")






# Considering the scenario 5 (no long-term survivors)

df1<-read_excel("results_initial_values_summarized.xlsx")%>% filter(Study=="Scenario 5")

df2<-df1 %>% filter(error_rate==0.005)

df_long <- df2 %>%
  pivot_longer(
    cols = starts_with("prop_error_abs_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_abs_a" = "a",
                            "prop_error_abs_b" = "b",
                            "prop_error_abs_psi" = "psi",
                            "prop_error_abs_phi" = "phi"))



p1<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum absolute error=0.005",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0.98,1),breaks=c(0.98,0.985,0.99,0.995,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )
p1


ggsave(file = "initial_values_plots_absolute_error_005_scenario5.pdf", width = 8, height = 8,dpi=300,bg="white")





df2<-df1 %>% filter(error_rate==0.001)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p1<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 0.1%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0.90,1),breaks=c(0.9,0.92,0.94,0.96,0.98,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )

p1


ggsave(file = "initial_values_plots_relative_error_001_scenario5.pdf", width = 8, height = 8,dpi=300,bg="white")




df2<-df1 %>% filter(error_rate==0.005)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p2<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 0.5%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0.90,1),breaks=c(0.9,0.92,0.94,0.96,0.98,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )

p2


ggsave(file = "initial_values_plots_relative_error_005_scenario5.pdf", width = 8, height = 8,dpi=300,bg="white")



df2<-df1 %>% filter(error_rate==0.01)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p3<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 1%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0.90,1),breaks=c(0.9,0.92,0.94,0.96,0.98,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )

p3


ggsave(file = "initial_values_plots_relative_error_01_scenario5.pdf", width = 8, height = 8,dpi=300,bg="white")




df2<-df1 %>% filter(error_rate==0.05)

df_long <- df2 %>% select(c(n:prop_error_phi)) %>%
  pivot_longer(
    cols = starts_with("prop_error_"), 
    names_to = "Parameter", 
    values_to = "Proportion"
  ) %>%
  mutate(Parameter = recode(Parameter,
                            "prop_error_a" = "a",
                            "prop_error_b" = "b",
                            "prop_error_psi" = "psi",
                            "prop_error_phi" = "phi"))



p4<-ggplot(df_long, aes(x = n, y = Proportion, color = Parameter, group = Parameter,shape = Parameter)) +
  geom_point(size = 4,position=position_jitter(h=0,w=40)) +
  labs(
    title = "Maximum relative error of 5%",
    x = "Sample size (n)",
    y = "Observed proportion",
    color = "Parameter"
  ) +
  theme_minimal(base_size = 16)+
  theme(legend.position = "bottom")+
  scale_x_continuous(breaks=c(200,400,600,800,1000))+
  scale_y_continuous(limits=c(0.90,1),breaks=c(0.9,0.92,0.94,0.96,0.98,1))+
  scale_shape_manual(
    values = c("a" = 16, "b" = 17, "psi" = 18, "phi" = 19),
    labels = c(expression(a), expression(b), expression(phi[1]),expression(psi[1]))
  ) +
  scale_color_manual(
    values = c("a" = "#F8766D", "b" = "#7CAE00",  "phi" = "#C77CFF","psi" = "#00BFC4"),
    labels = c(expression(a), expression(b), expression(phi[1]), expression(psi[1]))
  )

p4


ggsave(file = "initial_values_plots_relative_error_05_scenario5.pdf", width = 8, height = 8,dpi=300,bg="white")




plot <- ggpubr::ggarrange(p1+theme(axis.title.x = element_blank()),
                         p2 +theme(axis.title.y = element_blank(),
                                axis.title.x = element_blank()),
                  p3,
                      p4 + theme(axis.title.y = element_blank()),
                      ncol = 2,nrow=2, align = "hv",
                  #labels = "AUTO",
                  common.legend = TRUE,
                  legend = "bottom")
plot

ggsave(file = "initial_values_plots_relative_error_scenario5.pdf", width = 12, height = 10,dpi=300,bg="white")


