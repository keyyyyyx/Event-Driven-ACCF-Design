# accf_methods.R: design and analysis of event-driven active-controlled trial with counterfactual placebo.

# accf_design(): computes required number of events and enrollment size.
#   power, alpha       target power (beta in the manuscript) and nominal type I error
#   gamma, theta_des   preservation fraction of the null boundary, design preservation ratio
#   lambda_P           placebo hazard
#   var_log_lambda_P   sigma_P^2 / lambda_P^2: 1 / N_P for an observed external estimates
#   lambda_A           arm-A hazard, for constant hazards (Section 2.4)
#   Lambda_A           arm-A cumulative hazard function, for a time-varying arm-A hazard (Section 2.3)
#   lambda_A0          arm-A hazard at time 0 (default Lambda_A(h) / h, small h)
#   p_A, tau           proportion randomized to arm A; follow-up time used to set the enrollment size
# 
# Everyone enters at time 0 with no loss to follow-up. 
# Returns D_req (NA when the target power cannot be reached), 
#         D_cont (exact number before rounding up), 
#         n (smallest enrollment with D_req expected events by tau under the design alternative),
#         omega_E and d_alt (probability of an event by tau under the alternative).
accf_design <- function(power, gamma, theta_des, lambda_P, var_log_lambda_P,
                        lambda_A = NULL, Lambda_A = NULL, lambda_A0 = NULL,
                        p_A = 0.5, tau, alpha = 0.025, n_grid = 200000) {
  if (is.null(lambda_A) == is.null(Lambda_A))
    stop("Give exactly one of lambda_A and Lambda_A.")
  stopifnot(gamma > 0, gamma < 1, theta_des > gamma)
  p_E <- 1 - p_A
  z_gap <- qnorm(power) - qnorm(alpha)

  if (!is.null(lambda_A)) {
    # Constant hazards, rare events and common censoring.
    stopifnot(lambda_A < lambda_P)
    lambda_E0 <- lambda_P^(1 - gamma) * lambda_A^gamma      # boundary arm-E hazard
    lambda_E_des <- lambda_P^(1 - theta_des) * lambda_A^theta_des
    omega_E <- p_E * lambda_E0 / (p_E * lambda_E0 + p_A * lambda_A)
    numerator <- z_gap^2 * (
      omega_E + p_E^2 / p_A^2 * gamma^2 *
        (lambda_P / lambda_A)^(2 * (1 - gamma)) * (1 - omega_E))
    denominator <- omega_E^2 * (
      (theta_des - gamma)^2 * log(lambda_P / lambda_A)^2 -
        z_gap^2 * var_log_lambda_P * (1 - gamma)^2)
    d_alt <- p_A * (1 - exp(-lambda_A * tau)) +
      p_E * (1 - exp(-lambda_E_des * tau))
    finite <- denominator > 0
  } else {
    # Time-varying arm-A hazard, constant placebo hazard.
    if (is.null(lambda_A0)) {
      h <- tau * 1e-8
      lambda_A0 <- Lambda_A(h) / h
    }
    t <- seq(0, tau, length.out = n_grid + 1)
    # Average of the two end points of each grid interval (trapezoid rule):
    # int f dG is approximated by sum(mid(f) * diff(G)).
    mid <- function(x) 0.5 * (x[-1] + x[-length(x)])
    Lam_A <- Lambda_A(t)
    Lam_E <- function(g) {                    # (lambda_P t)^(1 - g) Lambda_A(t)^g
      out <- (lambda_P * t)^(1 - g) * Lam_A^g
      out[t <= 0] <- 0
      out
    }
    Lam_E0 <- Lam_E(gamma)
    Lam_Edes <- Lam_E(theta_des)
    y_A <- exp(-Lam_A)
    y_E0 <- exp(-Lam_E0)
    B_PA <- log(lambda_P * t) - log(Lam_A)
    B_PA[1] <- log(lambda_P / lambda_A0)  # at t = 0, where the ratio is 0 / 0
    q <- gamma * exp((1 - gamma) * B_PA)
    dq <- diff(q)
    v_E <- p_E * (1 - exp(-Lam_E0[n_grid + 1]))
    g_A <- y_E0 * q + c(rev(cumsum(rev(mid(y_E0) * dq))), 0)
    v_A <- (p_E^2 / p_A) * sum((mid(g_A)^2 / mid(y_A)) * diff(Lam_A))
    P_Delta <- Lam_E0 * (theta_des - gamma) * B_PA    # Lambda_E^0 Delta B_PA
    Bbar_Delta <- p_E * sum(mid(y_E0) * diff(P_Delta)) / v_E
    d_A <- p_A * (1 - exp(-Lam_A[n_grid + 1]))
    d_0 <- v_E + d_A
    d_alt <- p_E * (1 - exp(-Lam_Edes[n_grid + 1])) + d_A
    omega_E <- v_E / d_0
    numerator <- z_gap^2 * (omega_E + v_A / d_0)
    denominator <- omega_E^2 * (
      Bbar_Delta^2 - z_gap^2 * (1 - gamma)^2 * var_log_lambda_P)
    finite <- denominator > 0 & Bbar_Delta > 0
  }

  D_cont <- ifelse(finite, numerator / denominator, NA_real_)
  D_req <- as.integer(ceiling(D_cont))
  data.frame(var_log_lambda_P = var_log_lambda_P, D_req = D_req,
             D_cont = D_cont, n = as.integer(ceiling(D_req / d_alt)),
             omega_E = omega_E, d_alt = d_alt)
}


# accf_test(): testing the RAE hypothesis.
#   time               follow-up time from entry to the event or to censoring;
#   status             1 = event at `time`, 0 = censored
#   arm                "E" (experimental arm) or "A" (active control)
#   N_P, m             external placebo events and person-years
#   gamma              preservation fraction
#   kappa              assumed bias of the external estimate (Section 2.5)
#   variance           "constant" gives T_C (Section 2.4), "time-varying" gives T_TV (Section 2.2)
# If arm A has no events, lambda_A_hat = 0 and the statistic is not defined; 
# it is set to 0, so the null hypothesis is not rejected. 
# Returns the statistic, the decision, U, the variance and its components (arm E, arm A, external placebo), 
# the event counts and the external estimates.
accf_test <- function(time, status, arm, N_P, m, gamma, kappa = 1,
                      variance = c("constant", "time-varying"), alpha = 0.025) {
  variance <- match.arg(variance)
  stopifnot(length(time) == length(status), length(time) == length(arm),
            all(status %in% c(0, 1)), all(arm %in% c("E", "A")))
  g <- gamma
  is_E <- arm == "E"
  t_E <- time[is_E];  s_E <- status[is_E]
  t_A <- time[!is_E]; s_A <- status[!is_E]
  N_E <- sum(s_E)
  N_A <- sum(s_A)
  lambda_P_hat <- N_P / m / kappa
  var_log_lambda_P <- 1 / N_P

  if (N_A == 0) {
    return(list(statistic = 0, reject = FALSE, U = NA_real_,
                variance = NA_real_, components = c(E = NA, A = NA, P = NA),
                N_E = N_E, N_A = N_A, lambda_P_hat = lambda_P_hat,
                var_log_lambda_P = var_log_lambda_P))
  }

  ev_A <- t_A[s_A == 1]
  a_A <- sort(unique(ev_A))   # distinct event times a_1 < ... < a_J
  d_j <- tabulate(match(ev_A, a_A))   # number of events at each a_j
  Y_A <- .n_at_risk(t_A, a_A)
  Y_E <- .n_at_risk(t_E, a_A)
  Lambda_A_hat <- cumsum(d_j / Y_A)

  # Score: int Y_E dLambda_E0_hat is the sum of Lambda_E0_hat(t_i) over arm E.
  Lambda_A_E <- c(0, Lambda_A_hat)[findInterval(t_E, a_A) + 1]
  U <- N_E - sum((lambda_P_hat * t_E)^(1 - g) * Lambda_A_E^g)

  if (variance == "constant") {
    # Sigma_D^C hat: N_E, the arm-A risk-set term and the external term.
    PT_E <- sum(t_E)
    lambda_A_hat <- N_A / sum(t_A)
    lambda_E0_hat <- lambda_P_hat^(1 - g) * lambda_A_hat^g
    q0_sq <- g^2 * (lambda_P_hat / lambda_A_hat)^(2 * (1 - g))
    v_E <- N_E
    v_A <- q0_sq * sum(d_j * (Y_E / Y_A)^2)
    v_P <- (1 - g)^2 * var_log_lambda_P * (lambda_E0_hat * PT_E)^2
  } else {
    # Sigma_D hat: N_E, the time-varying arm-A term and the external term
    # with int Y_E dLambda_E0_hat = N_E - U. In the arm-A term,
    # Y_E(s) q(s) + int_s^tau Y_E dq equals the sum of q(t_i) over the
    # arm-E participants with t_i >= s.
    t_E_risk <- sort(t_E[t_E >= a_A[1]])
    q_E <- g * (lambda_P_hat * t_E_risk /
                  Lambda_A_hat[findInterval(t_E_risk, a_A)])^(1 - g)
    sum_q <- c(rev(cumsum(rev(q_E))), 0)
    G_hat <- sum_q[findInterval(a_A, t_E_risk, left.open = TRUE) + 1]
    v_E <- N_E
    v_A <- sum(d_j * G_hat^2 / Y_A^2)
    v_P <- (1 - g)^2 * (N_E - U)^2 * var_log_lambda_P
  }
  V <- v_E + v_A + v_P
  statistic <- U / sqrt(V)
  list(statistic = statistic, reject = statistic < qnorm(alpha), U = U,
       variance = V, components = c(E = v_E, A = v_A, P = v_P),
       N_E = N_E, N_A = N_A, lambda_P_hat = lambda_P_hat,
       var_log_lambda_P = var_log_lambda_P)
}


# accf_optimal_pA(): computes optimal randomization ratio (Section 2.6)
accf_optimal_pA <- function(gamma, lambda_P, lambda_A) {
  q0 <- gamma * (lambda_P / lambda_A)^(1 - gamma)
  q0 / (1 + q0)
}


# Number at risk just before each time in `at`: #{t >= at}.
.n_at_risk <- function(t, at) length(t) - findInterval(at, sort(t), left.open = TRUE)
