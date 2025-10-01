
#This R-code generates the Figures 3


library(dplyr)
library(tidyr)
library(ggplot2)
library(tibble)
library(ggh4x)
library(scales)


n_vec    <- c(200, 400, 1000, 2000, 5000)
params   <- c("a","b","psi1","phi1","p0","p1")



#Figure 3 (manuscript)

# ----- Scenario 1: Crossing curves -----
bias_s1 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200, -0.002,  0.003,  0.015,  0.086, -0.009, -0.005,
  400, -0.002,  0.003, -0.005,  0.032, -0.003, -0.001,
  1000, -0.001,  0.001,  0.001,  0.018, -0.001, -0.002,
  2000, -0.001,  0.001,  0.000,  0.009,  0.000, -0.001,
  5000,  0.000,  0.000,  0.000,  0.003, -0.001, -0.001
)
rmse_s1 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.055,  0.045,  0.404,  0.623,  0.089,  0.055,
  400,  0.045,  0.032,  0.290,  0.298,  0.063,  0.032,
  1000,  0.032,  0.000,  0.182,  0.167,  0.032,  0.032,
  2000,  0.000,  0.000,  0.130,  0.118,  0.032,  0.000,
  5000,  0.000,  0.000,  0.077,  0.071,  0.000,  0.000
)
cp_s1 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.941,  0.938,  0.950,  0.953,  0.948,  0.963,
  400,  0.944,  0.938,  0.946,  0.960,  0.955,  0.950,
  1000,  0.958,  0.946,  0.956,  0.960,  0.959,  0.943,
  2000,  0.944,  0.945,  0.933,  0.955,  0.947,  0.949,
  5000,  0.962,  0.958,  0.955,  0.944,  0.957,  0.952
)

# ----- Scenario 2: Non-crossing curves -----
bias_s2 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200, -0.002,  0.007,  0.000,  0.011, -0.005, -0.001,
  400, -0.003,  0.002, -0.003,  0.005,  0.001,  0.001,
  1000, -0.002,  0.002, -0.004,  0.006, -0.001, -0.001,
  2000, -0.002,  0.001, -0.001,  0.002,  0.000,  0.000,
  5000, -0.001,  0.001, -0.001,  0.001,  0.000,  0.000
)
rmse_s2 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.089,  0.077,  0.362,  0.164,  0.071,  0.032,
  400,  0.063,  0.055,  0.263,  0.118,  0.055,  0.032,
  1000,  0.045,  0.032,  0.161,  0.071,  0.032,  0.000,
  2000,  0.032,  0.032,  0.118,  0.055,  0.032,  0.000,
  5000,  0.000,  0.000,  0.071,  0.032,  0.000,  0.000
)
cp_s2 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.952,  0.948,  0.959,  0.954,  0.954,  0.939,
  400,  0.936,  0.923,  0.944,  0.950,  0.946,  0.938,
  1000,  0.949,  0.949,  0.944,  0.951,  0.951,  0.940,
  2000,  0.950,  0.945,  0.947,  0.956,  0.956,  0.946,
  5000,  0.949,  0.948,  0.945,  0.948,  0.955,  0.944
)


# Scenario 3: Proportional hazards
bias_s3 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.001,  0.001,  0.039,  0.982, -0.030, -0.014,
  400,  0.001,  0.001,  0.008,  0.634, -0.021, -0.010,
 1000,  0.000,  0.000,  0.003,  0.196, -0.010, -0.005,
 2000, -0.001,  0.001, -0.001,  0.091, -0.003, -0.001,
 5000,  0.000,  0.000,  0.001,  0.023, -0.003, -0.002
)
rmse_s3 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.045,  0.032,  0.377,  2.474,  0.145,  0.071,
  400,  0.032,  0.000,  0.274,  1.874,  0.110,  0.055,
 1000,  0.032,  0.000,  0.179,  0.878,  0.071,  0.032,
 2000,  0.000,  0.000,  0.130,  0.496,  0.045,  0.032,
 5000,  0.000,  0.000,  0.077,  0.226,  0.032,  0.000
)
cp_s3 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.953,  0.946,  0.963,  0.913,  0.926,  0.959,
  400,  0.921,  0.944,  0.946,  0.922,  0.937,  0.946,
 1000,  0.938,  0.941,  0.949,  0.933,  0.946,  0.950,
 2000,  0.945,  0.939,  0.941,  0.938,  0.946,  0.953,
 5000,  0.948,  0.953,  0.960,  0.948,  0.956,  0.947
)

# Scenario 4: Proportional odds
bias_s4 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200, -0.010,  0.020, -0.003,  0.114,  0.000, -0.001,
  400, -0.008,  0.011, -0.009,  0.049,  0.001,  0.001,
 1000, -0.004,  0.005, -0.004,  0.027,  0.000, -0.001,
 2000, -0.001,  0.002,  0.001,  0.009,  0.000,  0.000,
 5000, -0.001,  0.002, -0.001,  0.004,  0.000,  0.000
)
rmse_s4 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.161,  0.221,  0.313,  0.606,  0.063,  0.032,
  400,  0.114,  0.161,  0.224,  0.307,  0.045,  0.032,
 1000,  0.077,  0.100,  0.138,  0.187,  0.032,  0.000,
 2000,  0.055,  0.071,  0.100,  0.118,  0.000,  0.000,
 5000,  0.032,  0.045,  0.063,  0.077,  0.000,  0.000
)
cp_s4 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,  ~p0,    ~p1,
  200,  0.960,  0.938,  0.955,  0.950,  0.944,  0.928,
  400,  0.940,  0.942,  0.943,  0.955,  0.950,  0.930,
 1000,  0.945,  0.952,  0.950,  0.960,  0.938,  0.942,
 2000,  0.949,  0.951,  0.948,  0.964,  0.941,  0.945,
 5000,  0.954,  0.955,  0.946,  0.943,  0.958,  0.935
)




to_long <- function(df, scenario_label, metric){
  df %>%
    pivot_longer(-n, names_to = "param", values_to = "value") %>%
    mutate(Scenario = scenario_label,
           metric   = metric,
           param    = factor(param, levels = params))
}

bias_long <- bind_rows(
  to_long(bias_s1, "Scenario 1",  "Bias"),
  to_long(bias_s2, "Scenario 2", "Bias"),
  to_long(bias_s3, "Scenario 3",  "Bias"),
  to_long(bias_s4, "Scenario 4", "Bias")
  
)
rmse_long <- bind_rows(
  to_long(rmse_s1, "Scenario 1",  "RMSE"),
  to_long(rmse_s2, "Scenario 2", "RMSE"),
  to_long(rmse_s3, "Scenario 3",  "RMSE"),
  to_long(rmse_s4, "Scenario 4", "RMSE")
)
cp_long <- bind_rows(
  to_long(cp_s1,   "Scenario 1",  "CP95%"),
  to_long(cp_s2,   "Scenario 2", "CP95%"),
  to_long(cp_s3,   "Scenario 3",  "CP95%"),
  to_long(cp_s4,   "Scenario 4", "CP95%")
)


all_long <- bind_rows(bias_long, rmse_long, cp_long)


all_long <- all_long %>%
  mutate(param_lab = recode(as.character(param),
                            "a"    = "a",
                            "b"    = "b",
                            "psi1" = "psi[1]",
                            "phi1" = "phi[1]",
                            "p0"   = "p[0]",
                            "p1"   = "p[1]"),
         param_lab = factor(param_lab, levels = c("a","b","psi[1]","phi[1]","p[0]","p[1]")),
         metric    = factor(metric, levels = c("Bias","RMSE","CP95%")))


ref_lines <- tribble(
  ~metric,  ~yint,
  "Bias",    0,
  "RMSE",    0,
  "CP95%",   0.936,
  "CP95%",   0.964
) %>%
  mutate(metric = factor(metric, levels = levels(all_long$metric)))



all_long <- all_long %>% mutate(n = as.numeric(n))





g_all <- ggplot(all_long, aes(x = n, y = value, color = Scenario, shape = Scenario)) +
  geom_hline(data = ref_lines, aes(yintercept = yint),
             linetype = 2, color = "grey20", size = 0.8, inherit.aes = FALSE) +
  geom_point(size = 2.6) +
  geom_line(linewidth = 0.8) +
  facet_grid2(rows = vars(param_lab), cols = vars(metric),
              labeller = labeller(param_lab = label_parsed),
              scales = "free", independent = "all") +
  scale_x_log10(breaks = c(200, 400, 1000, 2000, 5000),
                labels = comma_format(accuracy = 1)) +
  facetted_pos_scales(
      y = list(
      metric == "CP95%" ~ scale_y_continuous(limits = c(0.90, 0.98),
                                             breaks = seq(0.90, 0.98, 0.02),
                                             labels = percent_format(accuracy = 1))
    )
  ) +
  labs(title = "",
       x = "Sample size (n)", y = NULL, color = NULL, shape = NULL) +
  theme_minimal(base_size = 20) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom",
        strip.text       = element_text(face = "bold"),
        panel.spacing.y  = unit(2, "lines"))

g_all

ggsave(file = "simulation_study_results_scenarios_1_4.pdf", plot=g_all,width = 20, height = 22,dpi=300,bg="white")




#Figure 3 - Supplementary material

# ----- Scenarios 5–8


bias_s5 <- tribble(
  ~n,   ~a,     ~b,      ~psi1,  ~phi1,
  200,  0.022, -0.001,   0.031,  0.457,
  400,  0.013, -0.001,   0.009,  0.108,
  1000,  0.002,  0.000,  -0.002,  0.071,
  2000,  0.001,  0.001,  -0.002,  0.017,
  5000,  0.001,  0.000,   0.003,  0.008
)
bias_s6 <- tribble(
  ~n,   ~a,     ~b,      ~psi1,  ~phi1,
  200,  0.026, -0.002,   0.052,  0.158,
  400,  0.016, -0.002,   0.024,  0.022,
  1000,  0.004,  0.000,   0.003,  0.031,
  2000,  0.001,  0.000,   0.001,  0.006,
  5000,  0.001,  0.000,   0.003,  0.005
)
bias_s7 <- tribble(
  ~n,   ~a,     ~b,      ~psi1,  ~phi1,
  200,  0.008, -0.001,   0.021,  0.175,
  400,  0.007, -0.001,   0.016,  0.029,
  1000,  0.003, -0.001,   0.008,  0.005,
  2000,  0.001,  0.000,   0.004,  0.000,
  5000,  0.001,  0.000,   0.005,  0.002
)
bias_s8 <- tribble(
  ~n,   ~a,     ~b,      ~psi1,  ~phi1,
  200,  0.029, -0.003,   0.072, -0.020,
  400,  0.018, -0.002,   0.035, -0.020,
  1000,  0.006, -0.001,   0.009, -0.001,
  2000,  0.002,  0.000,   0.003,  0.000,
  5000,  0.001,  0.000,   0.004,  0.001
)

# ----- Scenarios 5–8: RMSE -----
rmse_s5 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.105,  0.032,  0.313,  1.716,
  400,  0.071,  0.000,  0.214,  0.793,
  1000,  0.045,  0.000,  0.130,  0.394,
  2000,  0.032,  0.000,  0.095,  0.226,
  5000,  0.000,  0.000,  0.055,  0.141
)
rmse_s6 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.110,  0.032,  0.344,  0.964,
  400,  0.071,  0.000,  0.230,  0.406,
  1000,  0.045,  0.000,  0.141,  0.251,
  2000,  0.032,  0.000,  0.105,  0.161,
  5000,  0.000,  0.000,  0.063,  0.105
)
rmse_s7 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.055,  0.032,  0.344,  0.727,
  400,  0.032,  0.000,  0.237,  0.387,
  1000,  0.000,  0.000,  0.148,  0.210,
  2000,  0.000,  0.000,  0.105,  0.148,
  5000,  0.000,  0.000,  0.063,  0.089
)
rmse_s8 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.110,  0.032,  0.375,  0.321,
  400,  0.071,  0.000,  0.255,  0.219,
  1000,  0.045,  0.000,  0.155,  0.138,
  2000,  0.032,  0.000,  0.114,  0.095,
  5000,  0.000,  0.000,  0.071,  0.063
)

# ----- Scenarios 5–8: CP(95%) -----
cp_s5 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.942,  0.909,  0.944,  0.914,
  400,  0.946,  0.926,  0.943,  0.932,
  1000,  0.950,  0.939,  0.961,  0.956,
  2000,  0.945,  0.952,  0.952,  0.966,
  5000,  0.940,  0.952,  0.952,  0.953
)
cp_s6 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.947,  0.907,  0.946,  0.919,
  400,  0.945,  0.930,  0.948,  0.941,
  1000,  0.947,  0.938,  0.967,  0.959,
  2000,  0.947,  0.955,  0.952,  0.967,
  5000,  0.948,  0.949,  0.946,  0.946
)
cp_s7 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.946,  0.911,  0.950,  0.968,
  400,  0.945,  0.930,  0.955,  0.962,
  1000,  0.948,  0.943,  0.952,  0.944,
  2000,  0.955,  0.951,  0.949,  0.951,
  5000,  0.955,  0.952,  0.949,  0.957
)
cp_s8 <- tribble(
  ~n,   ~a,     ~b,     ~psi1,  ~phi1,
  200,  0.943,  0.898,  0.945,  0.927,
  400,  0.943,  0.921,  0.952,  0.928,
  1000,  0.953,  0.940,  0.953,  0.952,
  2000,  0.945,  0.943,  0.951,  0.952,
  5000,  0.956,  0.945,  0.948,  0.947
)


params <- c("a","b","psi1","phi1")

to_long <- function(df, scenario_label, metric){
  df %>%
    pivot_longer(-n, names_to = "param", values_to = "value") %>%
    mutate(Scenario = scenario_label,
           metric   = metric,
           param    = factor(param, levels = params))
}

bias_long <- bind_rows(
  to_long(bias_s5, "Scenario 5", "Bias"),
  to_long(bias_s6, "Scenario 6", "Bias"),
  to_long(bias_s7, "Scenario 7", "Bias"),
  to_long(bias_s8, "Scenario 8", "Bias")
)
rmse_long <- bind_rows(
  to_long(rmse_s5, "Scenario 5", "RMSE"),
  to_long(rmse_s6, "Scenario 6", "RMSE"),
  to_long(rmse_s7, "Scenario 7", "RMSE"),
  to_long(rmse_s8, "Scenario 8", "RMSE")
)
cp_long <- bind_rows(
  to_long(cp_s5, "Scenario 5", "CP95%"),
  to_long(cp_s6, "Scenario 6", "CP95%"),
  to_long(cp_s7, "Scenario 7", "CP95%"),
  to_long(cp_s8, "Scenario 8", "CP95%")
)

all_long <- bind_rows(bias_long, rmse_long, cp_long) %>%
  mutate(
    param_lab = recode(as.character(param),
                       "a"    = "a",
                       "b"    = "b",
                       "psi1" = "psi[1]",
                       "phi1" = "phi[1]"),
    param_lab = factor(param_lab, levels = c("a","b","psi[1]","phi[1]")),
    metric    = factor(metric, levels = c("Bias","RMSE","CP95%")),
    n         = as.numeric(n)
  )


ref_lines <- tibble(
  metric = factor(c("CP95%","CP95%"), levels = levels(all_long$metric)),
  yint   = c(0.936, 0.964)
)


g_all <- ggplot(all_long, aes(x = n, y = value, color = Scenario, shape = Scenario)) +
  geom_hline(data = ref_lines, aes(yintercept = yint),
             linetype = 2, color = "grey20", size = 0.8, inherit.aes = FALSE) +
  geom_point(size = 2.6) +
  geom_line(linewidth = 0.8) +
  facet_grid2(rows = vars(param_lab), cols = vars(metric),
              labeller = labeller(param_lab = label_parsed),
              scales = "free", independent = "all") +
  scale_x_log10(breaks = c(200, 400, 1000, 2000, 5000),
                labels = comma_format(accuracy = 1)) +
  facetted_pos_scales(
    y = list(
      metric == "CP95%" ~ scale_y_continuous(limits = c(0.90, 0.98),
                                             breaks = seq(0.90, 0.98, 0.02),
                                             labels = percent_format(accuracy = 1))
    )
  ) +
  labs(title = "",
       x = "Sample size (n)", y = NULL, color = NULL, shape = NULL) +
  theme_minimal(base_size = 20) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom",
        strip.text       = element_text(face = "bold"),
        panel.spacing.y  = unit(2, "lines"))

g_all

ggsave(file = "simulation_study_results_scenarios_5_8.pdf", plot=g_all,width = 20, height = 22,dpi=300,bg="white")










#Figure 4 (manuscript)




bias_gr <- tribble(
  ~n,   ~alpha0, ~alpha1, ~beta0, ~beta1, ~psi0,   ~psi1,  ~phi0,  ~phi1,  ~p0,   ~p1,
  200,  -0.083,   0.075,   0.297,  -1.573, -9.892, 11.234,  0.228, -0.244, 0.017, -0.009,
  400,  -0.032,   0.030,   0.027,  -0.818, -3.175,  4.035,  0.193, -0.390, 0.003, -0.005,
  1000,  -0.007,   0.002,   0.115,  -0.604, -1.451,  2.013, -0.088, -0.211, 0.000, -0.002,
  2000,  -0.003,   0.000,   0.059,  -0.540, -0.688,  1.208, -0.049, -0.122, 0.000, -0.001,
  5000,   0.000,  -0.004,   0.053,  -0.240, -0.355,  0.558, -0.051, -0.059, -0.001, 0.000,
  10000,   0.000,  -0.001,   0.016,  -0.228, -0.130,  0.348, -0.015, -0.012, 0.000,  0.000,
  20000,   0.000,   0.001,   0.014,  -0.113, -0.091,  0.194, -0.013, -0.005, 0.000,  0.000
)

rmse_gr <- tribble(
  ~n,   ~alpha0, ~alpha1, ~beta0, ~beta1, ~psi0,  ~psi1,  ~phi0,  ~phi1,  ~p0,   ~p1,
  200,   0.150,   0.175,   1.321,  5.221, 17.909, 19.393,  2.207,  2.829, 0.090, 0.059,
  400,   0.083,   0.107,   0.948,  2.953,  9.149,  9.707,  1.500,  1.884, 0.065, 0.040,
  1000,   0.036,   0.061,   0.637,  2.655,  4.114,  4.905,  0.683,  1.210, 0.038, 0.025,
  2000,   0.026,   0.046,   0.490,  2.205,  2.679,  3.484,  0.534,  0.931, 0.028, 0.016,
  5000,   0.015,   0.032,   0.292,  1.507,  1.360,  2.020,  0.318,  0.592, 0.017, 0.010,
  10000,   0.012,   0.024,   0.180,  1.165,  0.754,  1.390,  0.199,  0.443, 0.013, 0.007,
  20000,   0.008,   0.018,   0.130,  0.765,  0.548,  0.943,  0.141,  0.321, 0.009, 0.005
)

cp_gr <- tribble(
  ~n,   ~alpha0, ~alpha1, ~beta0, ~beta1, ~psi0,  ~psi1,  ~phi0,  ~phi1,  ~p0,   ~p1,
  200,   0.940,   0.948,   0.886,  0.903,  0.947,  0.959,  0.960,  0.950, 0.927, 0.982,
  400,   0.946,   0.944,   0.917,  0.921,  0.936,  0.960,  0.958,  0.944, 0.941, 0.972,
  1000,   0.966,   0.937,   0.960,  0.886,  0.961,  0.948,  0.960,  0.910, 0.953, 0.970,
  2000,   0.948,   0.928,   0.934,  0.894,  0.951,  0.948,  0.933,  0.906, 0.950, 0.983,
  5000,   0.957,   0.930,   0.940,  0.919,  0.966,  0.950,  0.940,  0.934, 0.960, 0.978,
  10000,   0.934,   0.932,   0.962,  0.932,  0.966,  0.966,  0.952,  0.917, 0.949, 0.979,
  20000,   0.939,   0.943,   0.951,  0.948,  0.943,  0.960,  0.948,  0.950, 0.942, 0.977
)

# ---------- Long + Rotulagem ----------
params <- c("alpha0","alpha1","beta0","beta1","psi0","psi1","phi0","phi1","p0","p1")

to_long <- function(df, metric_label){
  df %>%
    pivot_longer(-n, names_to = "param", values_to = "value") %>%
    mutate(
      Scenario = "General regression",
      metric   = metric_label,
      param    = factor(param, levels = params)
    )
}

all_long <- bind_rows(
  to_long(bias_gr, "Bias"),
  to_long(rmse_gr, "RMSE"),
  to_long(cp_gr,   "CP95%")
) %>%
  mutate(
    param_lab = recode(as.character(param),
                       "alpha0"="alpha[0]","alpha1"="alpha[1]",
                       "beta0" ="beta[0]" ,"beta1" ="beta[1]" ,
                       "psi0"  ="psi[0]"  ,"psi1"  ="psi[1]"  ,
                       "phi0"  ="phi[0]"  ,"phi1"  ="phi[1]"  ,
                       "p0"    ="p[0]"    ,"p1"    ="p[1]"
    ),
    param_lab = factor(param_lab,
                       levels = c("alpha[0]","alpha[1]","beta[0]","beta[1]","psi[0]","psi[1]","phi[0]","phi[1]","p[0]","p[1]")
    ),
    metric = factor(metric, levels = c("Bias","RMSE","CP95%")),
    n = as.numeric(n)
  )

ref_lines <- tibble(
  metric = factor(c("CP95%","CP95%"), levels = levels(all_long$metric)),
  yint   = c(0.936, 0.964)
)



ref_zero <- tibble(
  metric = factor(c("Bias","RMSE"), levels = levels(all_long$metric)),
  yint   = c(0, 0)
)


g_all <- ggplot(all_long, aes(x = n, y = value,shape = Scenario)) +
  geom_hline(data = ref_lines, aes(yintercept = yint),
             linetype = 2, color = "grey20", size = 0.8, inherit.aes = FALSE) +
  geom_hline(data = ref_zero, aes(yintercept = yint),
             linetype = 2, color = "grey20", size = 0.8, inherit.aes = FALSE) +
  geom_point(size = 2.6, ) +
  geom_line(linewidth = 0.8) +
  facet_grid2(rows = vars(param_lab), cols = vars(metric),
              labeller = labeller(param_lab = label_parsed),
              scales = "free", independent = "all") +
  scale_x_log10(breaks = c(200, 400, 1000, 2000, 5000, 10000, 20000),
                labels = comma_format(accuracy = 1)) +
  facetted_pos_scales(
    y = list(
      metric == "RMSE"  ~ scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))),
      metric == "CP95%" ~ scale_y_continuous(limits = c(0.88, 0.98),
                                             breaks = seq(0.88, 0.98, 0.02),
                                             labels = scales::percent_format(accuracy = 1))
    )
  ) +
  labs(title = "",
       x = "Sample size (n)", y = NULL, color = NULL, shape = NULL) +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "none",
    strip.text       = element_text(face = "bold"),
    panel.spacing.y  = unit(2, "lines")
  )

g_all

ggsave(file = "simulation_study_results_study2_v1.pdf", plot=g_all,width = 20, height = 26,dpi=300,bg="white")


