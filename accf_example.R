# Example: design and analysis of one trial with accf_design() and accf_test().
source("accf_methods.R")

# Placebo incidence 0.03 per person-year; the active control has hazard ratio 2.2. 
# Null boundary gamma = 0.5. Design alternative: arm-E has a 25% lower hazard than the active control. 
# The external placebo estimate is based on 60 events in 2,000 person-years.
lambda_P <- 0.03
lambda_A <- lambda_P / 2.2
theta_des <- 1 - log(0.75) / log(lambda_P / lambda_A)
design <- accf_design(power = 0.8, gamma = 0.5, theta_des = theta_des,
                      lambda_P = lambda_P, var_log_lambda_P = 1 / 60,
                      lambda_A = lambda_A, p_A = 0.5, tau = 2)
design  # 42 events, 1,782 participants

# One trial under the design alternative, analyzed at the 42nd event.
set.seed(1)
n_A <- floor(design$n * 0.5)
T_E <- rexp(design$n - n_A, rate = 0.75 * lambda_A)
T_A <- rexp(n_A, rate = lambda_A)
t_stop <- sort(c(T_E, T_A))[design$D_req]
time <- pmin(c(T_E, T_A), t_stop)
status <- as.integer(c(T_E, T_A) <= t_stop)
arm <- rep(c("E", "A"), c(length(T_E), length(T_A)))
result <- accf_test(time, status, arm, N_P = 60, m = 2000, gamma = 0.5)
result$statistic
result$reject

# Waning efficacy of the active control (Scenario III): give the arm-A
# cumulative hazard instead of lambda_A. Here lambda_P / lambda_A(t) decreases
# from 1 / (1 - 0.65) at entry to 1 / (1 - 0.45) at 2 years.
lambda_A0 <- lambda_P * (1 - 0.65)
eta <- log((1 - 0.45) / (1 - 0.65)) / 2
Lambda_A <- function(t) lambda_A0 / eta * (exp(eta * t) - 1)
theta_des_tv <- 1 - log(0.75) / log(lambda_P * 2 / Lambda_A(2))
design_tv <- accf_design(power = 0.8, gamma = 0.5, theta_des = theta_des_tv,
                         lambda_P = lambda_P, var_log_lambda_P = 1 / 60,
                         Lambda_A = Lambda_A, lambda_A0 = lambda_A0, tau = 2)
design_tv  # 40 events
# The trial is then analyzed with accf_test(..., variance = "time-varying").

# Randomization ratio that minimizes the required number of events.
accf_optimal_pA(gamma = 0.5, lambda_P = lambda_P, lambda_A = lambda_A)
