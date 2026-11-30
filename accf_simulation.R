# accf_simulation.R: simulation studies of Section 3 (requires accf_methods.R).
# 
# Each replicate draws the external placebo count N_P, sizes the trial with
# accf_design() using 1 / N_P for sigma_P^2 / lambda_P^2, simulates one trial at
# the null boundary and one under the design alternative, and analyzes both with accf_test(). 
# Everyone enters at time 0 with no loss to follow-up; each trial stops at its D_req-th event.
# 
#   run_scenario_I(), run_scenario_II(), run_scenario_III()  Sections 3.1 to 3.3
#   run_kappa()        Section 3.4, violation of the consistency assumption
#   run_allocation()   Section 3.5, randomization ratio


# Scenario parameters ----

# Constant hazards (Scenarios I and II). 
# delta_star: design log hazard ratio of arm E to arm A,
# theta_des = 1 - delta_star / B_0 with B_0 = log(R_PA). 
# m: external placebo person-time.
scenario_constant <- function(R_PA, delta_star, lambda_P = 0.03, gamma = 0.5,
                              tau = 2, m = 2000, p_A = 0.5) {
  B0 <- log(R_PA)
  lambda_A <- lambda_P / R_PA
  theta_des <- 1 - delta_star / B0
  list(lambda_P = lambda_P, lambda_A = lambda_A,
       lambda_E0 = lambda_A * exp((1 - gamma) * B0),         # null boundary
       lambda_E_des = lambda_A * exp((1 - theta_des) * B0),  # design alternative
       gamma = gamma, theta_des = theta_des,
       delta_star = (1 - theta_des) * B0, R_PA = R_PA, B0 = B0,
       tau = tau, m = m, p_A = p_A)
}

# Scenario III: constant placebo hazard and waning efficacy of the active control,
# R_PA(t) = R_PA(0) exp(-eta t), so that lambda_A(t) = lambda_A(0) exp(eta t). 
# Design alternative has a constant preservation ratio theta_des = 1 - delta_star / B_PA(tau).
# `average` holds the constant parameters with the time-averaged arm-A hazard Lambda_A(tau) / tau.
scenario_waning <- function(R_PA_0 = 1 / (1 - 0.65), R_PA_tau = 1 / (1 - 0.45),
                            delta_star = log(0.75), lambda_P = 0.03,
                            gamma = 0.5, tau = 2, m = 2000, p_A = 0.5) {
  lambda_A0 <- lambda_P / R_PA_0
  eta <- -log(R_PA_tau / R_PA_0) / tau
  average <- scenario_constant(
    R_PA = lambda_P / (cumhaz_A_waning(tau, lambda_A0, eta) / tau),
    delta_star = delta_star, lambda_P = lambda_P, gamma = gamma, tau = tau,
    m = m, p_A = p_A)    # constant-hazard parameters at the time-averaged arm-A hazard
  list(lambda_P = lambda_P, lambda_A0 = lambda_A0, eta = eta,
       lambda_A_tau = lambda_A0 * exp(eta * tau),
       gamma = gamma, theta_des = average$theta_des,
       delta_star = average$delta_star, average = average,
       tau = tau, m = m, p_A = p_A)
}

# computes arm A cumulative hazard
cumhaz_A_waning <- function(t, lambda_A0, eta) lambda_A0 / eta * (exp(eta * t) - 1)


# Trial simulation ----
# One trial with n participants, floor(n p_A) of them in arm A.
# The trial stops at the D-th event; everyone still event-free is censored then.

# ends the trial at the D-th event across both arms 
# censors every participant still event-free at that time and returns the analysis data
stop_at_event <- function(T_E, T_A, D) {
  t_stop <- sort(c(T_E, T_A))[D]
  time_E <- pmin(T_E, t_stop)
  time_A <- pmin(T_A, t_stop)
  list(time = c(time_E, time_A),
       status = c(as.integer(T_E <= t_stop), as.integer(T_A <= t_stop)),
       arm = rep(c("E", "A"), c(length(T_E), length(T_A))),
       t_stop = t_stop, N_E = sum(T_E <= t_stop), N_A = sum(T_A <= t_stop),
       PT_E = sum(time_E), PT_A = sum(time_A))
}

# simulates one constant-hazard trial
simulate_trial_constant <- function(n, D, p_A, rate_E, rate_A) {
  n_A <- floor(n * p_A)
  T_E <- rexp(n - n_A, rate = rate_E)
  T_A <- rexp(n_A, rate = rate_A)
  stop_at_event(T_E, T_A, D)
}

# simulates one Scenario III trial
simulate_trial_waning <- function(n, D, p_A, lambda_A0, eta, t_grid, Lam_E_grid) {
  n_A <- floor(n * p_A)
  y <- -log(runif(n_A))
  T_A <- log1p(eta * y / lambda_A0) / eta
  y <- -log(runif(n - n_A))
  T_E <- approx(x = Lam_E_grid, y = t_grid, xout = y, ties = "ordered")$y
  T_E[is.na(T_E)] <- Inf
  stop_at_event(T_E, T_A, D)
}

# Simulation driver: for each target power, simulates n_rep replicates.
# Each replicate draws the external count N_P ~ Poisson(lambda_P_ext m), sizes the trial with accf_design(),
# simulates one trial at the null boundary and one under the design alternative,
# and analyzes both with accf_test(). 
#
#   n_rep, seed          replicates per target power and random seed
#
# Design parameters, passed to accf_design():
#   gamma                preservation fraction of the null boundary (also for the data and the test)
#   theta_des            design preservation ratio
#   lambda_P             placebo hazard assumed in the design
#   lambda_A             arm-A hazard, for a constant-hazard design, or
#   Lambda_A, lambda_A0  arm-A cumulative hazard function and hazard at time 0, for the time-varying design
#   p_A, tau             proportion randomized to arm A; follow-up time used to set the enrollment size
#
# True parameters for generating trial data with constant hazards (Scenarios I and II, Sections 3.4 and 3.5):
#   rate_A               arm-A hazard
#   rate_E_null          arm-E hazard at the null boundary (trials for the type I error)
#   rate_E_alt           arm-E hazard under the design alternative (trials for the power)
#
# True parameters for generating trial data with waning efficacy (Scenario III; used when eta is given):
#   lambda_P_true        placebo hazard
#   lambda_A0_true, eta  arm-A hazard at time 0 and its rate of increase:
#                        Lambda_A(t) = lambda_A0_true (exp(eta t) - 1) / eta
#   theta_alt            arm-E preservation ratio under the design alternative; 
#                        arm E has Lambda_E(t) = (lambda_P_true t)^(1 - theta) Lambda_A(t)^theta with
#                        theta = gamma at the null boundary and theta = theta_alt under the alternative.
#
# External placebo data:
#   lambda_P_ext, m      rate and person-years: N_P ~ Poisson(lambda_P_ext m)
#
# Analysis:
#   kappa                the test uses lambda_P_hat / kappa (Section 2.5)
#   variance             "constant" gives T_C, "time-varying" gives T_TV
#   power_set, alpha     target powers; one-sided level
#   keep_statistics      also return each replicate's statistics (used for the Scenario I figure)
simulate_design <- function(n_rep, seed, gamma, theta_des, lambda_P,
                            lambda_A = NULL, Lambda_A = NULL, lambda_A0 = NULL,
                            p_A, tau, rate_A = NULL, rate_E_null = NULL,
                            rate_E_alt = NULL, lambda_P_true = NULL,
                            lambda_A0_true = NULL, eta = NULL, theta_alt = NULL,
                            lambda_P_ext, m, kappa = 1, variance = "constant",
                            power_set = c(0.8, 0.9), alpha = 0.025,
                            keep_statistics = FALSE) {
  waning <- !is.null(eta)
  if (waning) {
    t_grid <- seq(0, 20 * tau, length.out = 20001)
    Lam_A_grid <- cumhaz_A_waning(t_grid, lambda_A0_true, eta)
    grid_null <- (lambda_P_true * t_grid)^(1 - gamma) * Lam_A_grid^gamma
    grid_alt <- (lambda_P_true * t_grid)^(1 - theta_alt) * Lam_A_grid^theta_alt
    grid_null[1] <- 0                                 # t = 0
    grid_alt[1] <- 0
  }
  set.seed(seed)
  N_max <- max(200, ceiling(3 * lambda_P_ext * m))
  columns <- c("N_P", "D", "n", "T_null", "T_alt", "PY_null", "PY_alt",
               "DE_null", "DA_null", "DE_alt", "DA_alt")
  summaries <- vector("list", length(power_set))
  kept <- vector("list", length(power_set))
  for (r in seq_along(power_set)) {
    power <- power_set[r]
    table_N_P <- accf_design(power, gamma, theta_des, lambda_P, 1 / seq_len(N_max),
                             lambda_A = lambda_A, Lambda_A = Lambda_A,
                             lambda_A0 = lambda_A0, p_A = p_A, tau = tau,
                             alpha = alpha)
    D_by_N_P <- table_N_P$D_req
    n_by_N_P <- table_N_P$n
    rec <- matrix(NA_real_, n_rep, length(columns),
                  dimnames = list(NULL, columns))
    b <- 0L
    while (b < n_rep) {
      N_P <- rpois(1, lambda_P_ext * m)
      if (N_P == 0) next
      if (N_P > N_max) stop("N_P is above N_max; increase N_max.")
      D <- D_by_N_P[N_P]
      n <- n_by_N_P[N_P]
      if (is.na(D)) next
      if (waning) {
        tr0 <- simulate_trial_waning(n, D, p_A, lambda_A0_true, eta, t_grid, grid_null)
        tr1 <- simulate_trial_waning(n, D, p_A, lambda_A0_true, eta, t_grid, grid_alt)
      } else {
        tr0 <- simulate_trial_constant(n, D, p_A, rate_E_null, rate_A)
        tr1 <- simulate_trial_constant(n, D, p_A, rate_E_alt, rate_A)
      }
      te0 <- accf_test(tr0$time, tr0$status, tr0$arm, N_P = N_P, m = m,
                       gamma = gamma, kappa = kappa, variance = variance,
                       alpha = alpha)
      te1 <- accf_test(tr1$time, tr1$status, tr1$arm, N_P = N_P, m = m,
                       gamma = gamma, kappa = kappa, variance = variance,
                       alpha = alpha)
      b <- b + 1L
      rec[b, ] <- c(N_P, D, n, te0$statistic, te1$statistic,
                    tr0$PT_E + tr0$PT_A, tr1$PT_E + tr1$PT_A,
                    tr0$N_E, tr0$N_A, tr1$N_E, tr1$N_A)
    }
    summaries[[r]] <- summarize_replicates(rec, power, alpha)
    if (keep_statistics)
      kept[[r]] <- rec[, c("D", "T_null", "T_alt")]
  }
  out <- list(summary = do.call(rbind, summaries))
  if (keep_statistics) {
    names(kept) <- paste0("power_", power_set)
    out$replicates <- kept
  }
  out
}

summarize_replicates <- function(rec, power, alpha) {
  z <- qnorm(alpha)
  data.frame(
    power = power,
    Nevent = mean(rec[, "D"]), Nevent_min = min(rec[, "D"]),
    Nevent_max = max(rec[, "D"]), Nenroll = mean(rec[, "n"]),
    null_PY = mean(rec[, "PY_null"]), alt_PY = mean(rec[, "PY_alt"]),
    null_DE = mean(rec[, "DE_null"]), null_DA = mean(rec[, "DA_null"]),
    alt_DE = mean(rec[, "DE_alt"]), alt_DA = mean(rec[, "DA_alt"]),
    type1 = mean(rec[, "T_null"] < z), emp_power = mean(rec[, "T_alt"] < z),
    null_no_A_event = mean(rec[, "DA_null"] == 0))
}

# computes the theoretical mean of T_C under the design alternative.
planned_mean_constant <- function(sc, D) {
  g <- sc$gamma
  p_E <- 1 - sc$p_A
  lambda_E0 <- sc$lambda_P^(1 - g) * sc$lambda_A^g
  omega_E <- p_E * lambda_E0 / (p_E * lambda_E0 + sc$p_A * sc$lambda_A)
  Sigma <- D * (omega_E + p_E^2 / sc$p_A^2 * g^2 *
                  (sc$lambda_P / sc$lambda_A)^(2 * (1 - g)) * (1 - omega_E) +
                  1 / (sc$lambda_P * sc$m) * (1 - g)^2 * omega_E^2 * D)
  -(sc$theta_des - g) * log(sc$lambda_P / sc$lambda_A) * omega_E * D / sqrt(Sigma)
}


# Sections 3.1 to 3.5 ----
run_scenario_I <- function(n_rep, seed = 2026) {
  sc <- scenario_constant(R_PA = 2.2, delta_star = log(0.75))
  res <- simulate_design(n_rep, seed = seed, gamma = sc$gamma,
                         theta_des = sc$theta_des, lambda_P = sc$lambda_P,
                         lambda_A = sc$lambda_A, p_A = sc$p_A, tau = sc$tau,
                         rate_A = sc$lambda_A, rate_E_null = sc$lambda_E0,
                         rate_E_alt = sc$lambda_E_des,
                         lambda_P_ext = sc$lambda_P, m = sc$m,
                         keep_statistics = TRUE)
  res$scenario <- sc
  res$planned_mean <- planned_mean_constant(sc, res$summary$Nevent)
  res
}

run_scenario_II <- function(n_rep, seed = 2026) {
  sc <- scenario_constant(R_PA = 10, delta_star = log(1))
  res <- simulate_design(n_rep, seed = seed, gamma = sc$gamma,
                         theta_des = sc$theta_des, lambda_P = sc$lambda_P,
                         lambda_A = sc$lambda_A, p_A = sc$p_A, tau = sc$tau,
                         rate_A = sc$lambda_A, rate_E_null = sc$lambda_E0,
                         rate_E_alt = sc$lambda_E_des,
                         lambda_P_ext = sc$lambda_P, m = sc$m)
  res$scenario <- sc
  res
}

# Four designs for the same waning-efficacy data
run_scenario_III <- function(n_rep, seed = 2026) {
  sc <- scenario_waning()
  working <- list(
    "Start of trial" = scenario_constant(
      R_PA = sc$lambda_P / sc$lambda_A0, delta_star = sc$delta_star),
    "Time-averaged" = sc$average,
    "End of trial" = scenario_constant(
      R_PA = sc$lambda_P / sc$lambda_A_tau, delta_star = sc$delta_star))
  rows <- vector("list", 4)
  for (j in 1:3) {
    w <- working[[j]]
    res <- simulate_design(n_rep, seed = seed, gamma = w$gamma,
                           theta_des = w$theta_des, lambda_P = w$lambda_P,
                           lambda_A = w$lambda_A, p_A = w$p_A, tau = w$tau,
                           lambda_P_true = sc$lambda_P,
                           lambda_A0_true = sc$lambda_A0, eta = sc$eta,
                           theta_alt = sc$theta_des, lambda_P_ext = sc$lambda_P,
                           m = sc$m, variance = "constant")
    rows[[j]] <- data.frame(design_case = names(working)[j],
                            lambda_A_design = w$lambda_A, res$summary)
  }
  res <- simulate_design(n_rep, seed = seed, gamma = sc$gamma,
                         theta_des = sc$theta_des, lambda_P = sc$lambda_P,
                         Lambda_A = function(t) cumhaz_A_waning(t, sc$lambda_A0, sc$eta),
                         lambda_A0 = sc$lambda_A0, p_A = sc$p_A, tau = sc$tau,
                         lambda_P_true = sc$lambda_P,
                         lambda_A0_true = sc$lambda_A0, eta = sc$eta,
                         theta_alt = sc$theta_des, lambda_P_ext = sc$lambda_P,
                         m = sc$m, variance = "time-varying")
  rows[[4]] <- data.frame(design_case = "Fully time-varying",
                          lambda_A_design = NA_real_, res$summary)
  list(summary = do.call(rbind, rows), scenario = sc)
}

# Data from the Scenario I hazard ratios with placebo hazard lambda_P_ext / kappa_true;
# external data at lambda_P_ext; design and analysis with kappa_design.
run_kappa <- function(n_rep, seed = 2026, kappa_design = 1.5,
                      kappa_true_grid = c(0.75, 0.875, 1, 1.25, 1.5, 1.75,
                                          2, 2.25, 2.5, 2.75, 3),
                      lambda_P_ext = 0.03) {
  sc_design <- scenario_constant(R_PA = 2.2, delta_star = log(0.75),
                                 lambda_P = lambda_P_ext / kappa_design)
  rows <- vector("list", length(kappa_true_grid))
  for (j in seq_along(kappa_true_grid)) {
    sc_true <- scenario_constant(R_PA = 2.2, delta_star = log(0.75),
                                 lambda_P = lambda_P_ext / kappa_true_grid[j])
    res <- simulate_design(n_rep, seed = seed, gamma = sc_design$gamma,
                           theta_des = sc_design$theta_des,
                           lambda_P = sc_design$lambda_P,
                           lambda_A = sc_design$lambda_A, p_A = sc_design$p_A,
                           tau = sc_design$tau, rate_A = sc_true$lambda_A,
                           rate_E_null = sc_true$lambda_E0,
                           rate_E_alt = sc_true$lambda_E_des,
                           lambda_P_ext = lambda_P_ext, m = sc_true$m,
                           kappa = kappa_design)
    rows[[j]] <- data.frame(kappa_true = kappa_true_grid[j],
                            lambda_P_true = sc_true$lambda_P, res$summary)
  }
  list(summary = do.call(rbind, rows), kappa_design = kappa_design,
       lambda_P_ext = lambda_P_ext)
}

# Scenario I with p_A = 0.2, ..., 0.8 (p_E = 1 - p_A);
# the event target and enrollment are calculated for each p_A.
# The p_A = 0.5 run is Scenario I and is not repeated here.
run_allocation <- function(n_rep, seed = 2026,
                           p_A_grid = c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8)) {
  rows <- vector("list", length(p_A_grid))
  for (j in seq_along(p_A_grid)) {
    sc <- scenario_constant(R_PA = 2.2, delta_star = log(0.75), p_A = p_A_grid[j])
    res <- simulate_design(n_rep, seed = seed, gamma = sc$gamma,
                           theta_des = sc$theta_des, lambda_P = sc$lambda_P,
                           lambda_A = sc$lambda_A, p_A = sc$p_A, tau = sc$tau,
                           rate_A = sc$lambda_A, rate_E_null = sc$lambda_E0,
                           rate_E_alt = sc$lambda_E_des,
                           lambda_P_ext = sc$lambda_P, m = sc$m)
    rows[[j]] <- data.frame(p_A = p_A_grid[j], res$summary)
  }
  list(summary = do.call(rbind, rows))
}
