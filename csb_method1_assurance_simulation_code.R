

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
  library(tidyr)
  library(MASS)
  library(quantreg)
  library(parallel)
  library(tictoc)
})

############################################################
## 0. User-tunable configuration
############################################################


# eta_C1 <- (tau_A_target - tau_RoW_target) / 0.5
# eta_C2 <- (tau_A_target - tau_RoW_target) / 0.2
# eta_C3 <- (tau_A_target - tau_RoW_target) / pnorm(0.25)

make_default_config <- function() {
  list(
    seed = 20260507,
    
    ## Simulation size
    n_rep = 300,
    save_every = 50,
    out_file = "/cwork/cl703/assurance/csb_method1_results_v9.rds",
    
    ## Trial allocation
    N = 500,
    n_A_grid = c(80, 100, 120, 150, 200),
    
    ## Method 1 thresholds: Pr(D_A / D_All > q)
    q_grid = c(0.5, 0.7),
    
    ## Global success rule for conditional Method 1 assurance
    global_alpha = 0.025,
    global_test = "one_sided_positive",
    global_estimator = "ancova",
    interaction_alpha = 0.10,
    
    ## Covariate scenarios: E, C1, C2, C3
    covariate_scenarios = c("E", "C1", "C2", "C3"),
    
    ## Effect modification scenarios.
    ## Treatment effect = scenario-level effect + eta1*X1 + eta2*X2.
    effect_modification = list(
      EM0 = c(eta1 = 0.00, eta2 = 0.00),
      EM1 = c(eta1 = -0.07, eta2 = -0.07),
      EM2 = c(eta1 = -0.1, eta2 = -0.1),
      EM3 = c(eta1 = -0.14, eta2 = -0.14),
      EM4 = c(eta1 = -0.28, eta2 = -0.28),
      
      EM5 = c(eta1 =-0.04, eta2 = -0.04)
    ),
    
    ## Combined effect/outcome-shift scenarios.
    ## tau_A: target Region A base effect.
    ## tau_RoW_target: desired average RoW base effect.
    ## rho_row_A_like: proportion of RoW subjects with Region-A-like base effect tau_A.
    ## The remaining 1-rho_row_A_like RoW subjects get a shifted effect so that
    ## the average RoW base effect equals tau_RoW_target.
    ## b0 is the control-arm outcome shift for shifted RoW subjects.
    # effect_drift_scenarios = tibble::tribble(
    #   ~scenario,             ~tau_A, ~tau_RoW_target, ~rho_row_A_like, ~b0,
    #   "S1_equal_035",        0.35,   0.35,            1.00,            0.00,
    #   "S2_A_10pct_less",     0.315,  0.35,            0.50,            0.00,
    #   "S3_A_20pct_less",     0.28,   0.35,            0.50,            0.00,
    #   "S4_A_severe_less",    0.21,   0.35,            0.50,            0.00,
    #   "S5_equal_030",        0.30,   0.30,            1.00,            0.00,
    #   "S6_A_less_030",       0.24,   0.30,            0.50,            0.00,
    #   "S7_larger_moderate",  0.32,   0.40,            0.50,            0.00,
    #   "S8_var_hetero",       0.35,   0.35,            1.00,            0.00,
    #   "S9_A_null_RoW_pos",   0.00,   0.35,            0.50,            0.00,
    #   "S10_equal_0315",      0.315,   0.315,            1.00,          0.00,
    #   "S11_equal_028",       0.28,   0.28,            1.00,            0.00,
    #   "S12_equal_021",       0.21,   0.21,            1.00,            0.00,
    # 
    # ),
    
    effect_drift_scenarios = tibble::tribble(
      ~scenario,                     ~tau_A, ~tau_RoW_target, ~rho_row_A_like, ~b0,
      
      ## No outcome shift / equal effect
      "S1_equal_035",                 0.35,   0.35,            1.00,            0.00,
      
      ## Outcome shift, b0 = 0, 50% comparable
      "S2_A_10pct_less_rho50_b0_0",   0.315,  0.35,            0.50,            0.00,
      "S3_A_20pct_less_rho50_b0_0",   0.280,  0.35,            0.50,            0.00,
      "S4_A_40pct_less_rho50_b0_0",   0.210,  0.35,            0.50,            0.00,
      
      ## Outcome shift, b0 = 0.40, 50% comparable
      "S13_A_10pct_less_rho50_b0_040", 0.315, 0.35,            0.50,            0.40,
      "S14_A_20pct_less_rho50_b0_040", 0.280, 0.35,            0.50,            0.40,
      "S15_A_40pct_less_rho50_b0_040", 0.210, 0.35,            0.50,            0.40,
      
      ## Outcome shift, b0 = 0.40, 20% comparable
      "S16_A_10pct_less_rho20_b0_040", 0.315, 0.35,            0.20,            0.40,
      "S17_A_20pct_less_rho20_b0_040", 0.280, 0.35,            0.20,            0.40,
      "S18_A_40pct_less_rho20_b0_040", 0.210, 0.35,            0.20,            0.40,
      
      ## Covariate-shift-only benchmark scenarios
      "S10_equal_0315",               0.315,  0.315,           1.00,            0.00,
      "S11_equal_028",                0.280,  0.280,           1.00,            0.00,
      "S12_equal_021",                0.210,  0.210,           1.00,            0.00
    ),
    
    
    
    ## Baseline/outcome model coefficients
    alpha1 = 0.5,
    alpha2 = 0.5,
    beta_y0 = 0.5,
    sigma_A = 1.0,
    sigma_RoW = 1.0,
    sigma_A_var_hetero = 1.1,
    
    ## Treatment assignment
    randomization = "stratified",
    p_treat = 0.5,
    
    ## Estimation choices
    outcome_formula = Y ~ X1 + X2,
    qhat_method = "pS_est",
    weight = "none",
    use_variance_ratio = TRUE,
    min_selected_per_arm = 5,
    cv_fold = 10,
    
    ## Conformal score options
    
    conformal_score = "residual",   # "residual" or "cqr"
    conformal_formula = Y ~ X1 + X2,
    alpha_cqr = 0.10,
    
    ## Region-A estimator SE
    region_se_type = "original",
    n_boot = 100,
    
    ## CSB gamma tuning
    gamma_strategy = "fast_effect",
    gamma_grid = seq(0, 1, by = 0.1),
    fixed_gamma0 = 0.5,
    fixed_gamma1 = 0.5,
    n_rep_gamma = 50,
    parallel_gamma = FALSE,
    n_cores_gamma = max(1, parallel::detectCores(logical = FALSE) - 1),
    
    ## Fisher randomization test
    run_frt = FALSE,
    n_frt = 500,
    frt_alpha = 0.05,
    frt_test = "two_sided",
    frt_reselect_csb = TRUE,
    frt_use_fixed_gamma = TRUE,
    frt_seed_offset = 100000
  )
}

############################################################
## 1. Helper functions
############################################################

ESS <- function(w) {
  if (length(w) == 0 || !is.finite(sum(w^2)) || sum(w^2, na.rm = TRUE) <= 0) return(0)
  sum(w, na.rm = TRUE)^2 / sum(w^2, na.rm = TRUE)
}

safe_var <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1) return(1e-8)
  v <- stats::var(x)
  if (!is.finite(v) || v <= 1e-8) v <- 1e-8
  v
}

as_num_vec <- function(x) {
  if (is.null(x)) return(numeric(0))
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.list(x)) x <- unlist(x, recursive = TRUE, use.names = FALSE)
  x <- suppressWarnings(as.numeric(x))
  x[is.finite(x)]
}

safe_se_mean <- function(x) {
  x <- as_num_vec(x)
  if (length(x) <= 1) return(NA_real_)
  stats::sd(x) / sqrt(length(x))
}

as_index_vec <- function(x) {
  if (is.null(x)) return(integer(0))
  if (is.list(x)) x <- unlist(x, recursive = TRUE, use.names = FALSE)
  if (length(x) == 0) return(integer(0))
  as.integer(x[is.finite(x)])
}

repeat_one_row <- function(df, n) {
  df[rep(1, n), , drop = FALSE]
}

safe_glm_predict <- function(formula, data_fit, data_pred) {
  data_fit <- as.data.frame(data_fit)
  data_pred <- as.data.frame(data_pred)
  if (nrow(data_fit) < 5 || length(unique(data_fit$Y)) < 2) {
    return(rep(mean(data_fit$Y, na.rm = TRUE), nrow(data_pred)))
  }
  fit <- tryCatch(glm(formula, data = data_fit, family = gaussian()), error = function(e) NULL)
  if (is.null(fit)) return(rep(mean(data_fit$Y, na.rm = TRUE), nrow(data_pred)))
  pred <- tryCatch(as.numeric(predict(fit, newdata = data_pred, type = "response")),
                   error = function(e) rep(mean(data_fit$Y, na.rm = TRUE), nrow(data_pred)))
  pred
}

normal_density_ratio <- function(x, mean_A, mean_RoW, sd_A = 1, sd_RoW = 1) {
  dnorm(x, mean = mean_A, sd = sd_A) / pmax(dnorm(x, mean = mean_RoW, sd = sd_RoW), 1e-12)
}

bern_density_ratio <- function(x, p_A, p_RoW) {
  num <- ifelse(x == 1, p_A, 1 - p_A)
  den <- ifelse(x == 1, p_RoW, 1 - p_RoW)
  num / pmax(den, 1e-12)
}

get_zcrit <- function(alpha, global_test) {
  if (global_test == "one_sided_positive") qnorm(1 - alpha) else qnorm(1 - alpha / 2)
}

############################################################
## 2. Data-generating process
############################################################

make_covariates <- function(n_A, n_RoW, covariate_scenario = "E") {
  n <- n_A + n_RoW
  R <- c(rep(1, n_A), rep(0, n_RoW))
  X1 <- X2 <- rep(NA_real_, n)
  
  if (covariate_scenario == "E") {
    X1[R == 1] <- rnorm(n_A, 0, 1)
    X1[R == 0] <- rnorm(n_RoW, 0, 1)
    X2[R == 1] <- rbinom(n_A, 1, 0.40)
    X2[R == 0] <- rbinom(n_RoW, 1, 0.40)
  } else if (covariate_scenario == "C1") {
    X1[R == 1] <- rnorm(n_A, 0.5, 1)
    X1[R == 0] <- rnorm(n_RoW, 0, 1)
    X2[R == 1] <- rbinom(n_A, 1, 0.40)
    X2[R == 0] <- rbinom(n_RoW, 1, 0.40)
  } else if (covariate_scenario == "C2") {
    X1[R == 1] <- rnorm(n_A, 0, 1)
    X1[R == 0] <- rnorm(n_RoW, 0, 1)
    X2[R == 1] <- rbinom(n_A, 1, 0.60)
    X2[R == 0] <- rbinom(n_RoW, 1, 0.40)
  } else if (covariate_scenario == "C3") {
    rho_x <- 0.5
    Sigma <- matrix(c(1, rho_x, rho_x, 1), 2, 2)
    ZA <- MASS::mvrnorm(n_A, mu = c(0.5, 0.25), Sigma = Sigma)
    ZE <- MASS::mvrnorm(n_RoW, mu = c(0, 0), Sigma = Sigma)
    X1[R == 1] <- ZA[, 1]
    X1[R == 0] <- ZE[, 1]
    X2[R == 1] <- as.numeric(ZA[, 2] > 0)
    X2[R == 0] <- as.numeric(ZE[, 2] > 0)
  } else {
    stop("Unknown covariate_scenario")
  }
  
  tibble(id = seq_len(n), R = R, X1 = X1, X2 = X2)
}


get_covariate_means <- function(covariate_scenario) {
  if (covariate_scenario == "E") {
    list(mu_X1_A = 0,   mu_X2_A = 0.40,
         mu_X1_RoW = 0, mu_X2_RoW = 0.40)
  } else if (covariate_scenario == "C1") {
    list(mu_X1_A = 0.5, mu_X2_A = 0.40,
         mu_X1_RoW = 0, mu_X2_RoW = 0.40)
  } else if (covariate_scenario == "C2") {
    list(mu_X1_A = 0,   mu_X2_A = 0.60,
         mu_X1_RoW = 0, mu_X2_RoW = 0.40)
  } else if (covariate_scenario == "C3") {
    list(mu_X1_A = 0.5, mu_X2_A = pnorm(0.25),
         mu_X1_RoW = 0, mu_X2_RoW = 0.50)
  } else {
    stop("Unknown covariate_scenario")
  }
}

compute_true_qhat <- function(dat, covariate_scenario) {
  if (covariate_scenario == "E") {
    rep(1, nrow(dat))
  } else if (covariate_scenario == "C1") {
    normal_density_ratio(dat$X1, mean_A = 0.5, mean_RoW = 0) *
      bern_density_ratio(dat$X2, p_A = 0.40, p_RoW = 0.40)
  } else if (covariate_scenario == "C2") {
    normal_density_ratio(dat$X1, mean_A = 0, mean_RoW = 0) *
      bern_density_ratio(dat$X2, p_A = 0.60, p_RoW = 0.40)
  } else {
    ps <- glm(R ~ X1 + X2, data = dat, family = binomial())$fitted.values
    ps / pmax(1 - ps, 1e-8)
  }
}

assign_treatment <- function(dat, p_treat = 0.5, randomization = "stratified") {
  dat <- dat %>% mutate(A = NA_integer_)
  if (randomization == "stratified") {
    for (rr in c(0, 1)) {
      idx <- which(dat$R == rr)
      n <- length(idx)
      n1 <- round(n * p_treat)
      dat$A[idx] <- sample(c(rep(1, n1), rep(0, n - n1)))
    }
  } else {
    n <- nrow(dat)
    n1 <- round(n * p_treat)
    dat$A <- sample(c(rep(1, n1), rep(0, n - n1)))
  }
  dat
}

reassign_treatment <- function(dat, randomization = "stratified", p_treat = 0.5, target_only = TRUE) {
  out <- dat
  if (target_only) {
    idx <- which(out$R == 1)
    n <- length(idx)
    if (randomization == "stratified" || randomization == "complete") {
      n1 <- sum(out$A[idx] == 1)
      out$A[idx] <- sample(c(rep(1, n1), rep(0, n - n1)))
    } else {
      out$A[idx] <- rbinom(n, 1, p_treat)
    }
  } else {
    out <- assign_treatment(out %>% dplyr::select(-A), p_treat = p_treat, randomization = randomization)
  }
  out$Y <- out$A * out$Y1 + (1 - out$A) * out$Y0
  out
}

generate_trial <- function(n_A, N, covariate_scenario,
                           tau_A, tau_RoW_target, eta1, eta2,
                           rho_row_A_like, b0,
                           alpha1, alpha2, beta_y0,
                           sigma_A, sigma_RoW,
                           randomization, p_treat, qhat_method) {
  n_RoW <- N - n_A
  dat <- make_covariates(n_A, n_RoW, covariate_scenario)
  dat <- assign_treatment(dat, p_treat = p_treat, randomization = randomization)
  
  cov_means <- get_covariate_means(covariate_scenario)
  
  tau0_A <- tau_A -
    eta1 * cov_means$mu_X1_A -
    eta2 * cov_means$mu_X2_A
  # tau0_RoW <- tau_RoW_target -
  #   eta1 * cov_means$mu_X1_RoW -
  #   eta2 * cov_means$mu_X2_RoW
  
  dat <- dat %>%
    mutate(
      Y_base = 0.5 * X1 + 0.5 * X2 + rnorm(n(), 0, 1),
      
      # tau_x_no_drift = tau_A + eta1 * X1 + eta2 * X2,
      # mu0 = alpha1 * X1 + alpha2 * X2 + beta_y0 * Y_base,
      #tau_x_no_drift = tau_A + eta1 * X1 + eta2 * X2,
      tau_x_no_drift = tau0_A + eta1 * X1 + eta2 * X2,
      #tau_x_no_drift = tau0_RoW + eta1 * X1 + eta2 * X2,
      
      tau_true = tau_x_no_drift,
      mu0 = alpha1 * X1 + alpha2 * X2 + beta_y0 * Y_base,
      
      sigma = ifelse(R == 1, sigma_A, sigma_RoW),
      Y0 = mu0 + rnorm(n(), 0, sigma),
      Y1 = mu0 + tau_x_no_drift + rnorm(n(), 0, sigma),
      incompat = 0L,
      b0_induced = 0,
      b1_induced = 0,
      biased_observed = 0L,
      tau_shifted_base = NA_real_
    )
  
  ## Outcome-shift construction for RoW.
  ## A proportion rho_row_A_like of RoW has Region-A-like base effect tau_A.
  ## The remaining shifted RoW subjects get tau_shifted_base so that the
  ## average RoW base effect equals tau_RoW_target.
  idx_row <- which(dat$R == 0)
  
  if (length(idx_row) > 0 && rho_row_A_like < 1) {
    n_shift <- round(length(idx_row) * (1 - rho_row_A_like))
    shifted <- sample(idx_row, n_shift)
    
    # tau_shifted <- (tau_RoW_target - rho_row_A_like * tau_A) /
    #  pmax(1 - rho_row_A_like, 1e-8)
    
    ## For shifted RoW subjects:
    ## new effect = (Y1 - b1) - (Y0 - b0) = old effect - (b1 - b0).
    ## Here old base effect is tau_A, so choose b1 so shifted base effect
    ## becomes tau_shifted.
    # b1 <- b0 + tau_A - tau_shifted
    
    # tau_RoW_compatible_mean <- mean(dat$tau_true[idx_row], na.rm = TRUE)
    tau_RoW_compatible_mean <-
      tau0_A +
      eta1 * cov_means$mu_X1_RoW +
      eta2 * cov_means$mu_X2_RoW
    # tau_RoW_compatible_mean <-
    #   tau0_RoW +
    #   eta1 * cov_means$mu_X1_RoW +
    #   eta2 * cov_means$mu_X2_RoW
    
    tau_shifted <- (tau_RoW_target - rho_row_A_like * tau_RoW_compatible_mean) /
      pmax(1 - rho_row_A_like, 1e-8)
    
    b1_vec <- b0 + dat$tau_true[shifted] - tau_shifted
    
    
    dat$incompat[shifted] <- 1L
    # dat$b1_induced[shifted] <- b1
    # dat$tau_shifted_base[shifted] <- tau_shifted
    # 
    # #new
    # dat$tau_true[shifted] <- dat$tau_true[shifted] - (b1 - b0)
    # dat$Y0[shifted] <- dat$Y0[shifted] - b0
    # dat$Y1[shifted] <- dat$Y1[shifted] - b1
    dat$b0_induced[shifted] <- b0
    dat$b1_induced[shifted] <- b1_vec
    dat$tau_shifted_base[shifted] <- tau_shifted
    dat$tau_true[shifted] <- tau_shifted
    dat$Y0[shifted] <- dat$Y0[shifted] - b0
    dat$Y1[shifted] <- dat$Y1[shifted] - b1_vec
  }
  
  dat <- dat %>%
    mutate(
      Y = A * Y1 + (1 - A) * Y0,
      
      ## Corner-case correction:
      ## A subject is really biased only if their observed arm was shifted.
      ## If b0 = 0, incompatible controls are not counted as biased.
      ## If b1 = 0, incompatible treated subjects are not counted as biased.
      biased_observed = as.integer(
        R == 0 & incompat == 1 &
          (
            (A == 1 & abs(b1_induced) > 1e-12) |
              (A == 0 & abs(b0_induced) > 1e-12)
          )
      ),
      
      U_obs = NA_real_,
      pp1 = NA_real_,
      pp0 = 1
    )
  
  if (qhat_method == "pS_true") {
    dat$pp1 <- compute_true_qhat(dat, covariate_scenario)
  } else if (qhat_method == "none") {
    dat$pp1 <- 1
  } else {
    ps <- glm(R ~ X1 + X2, data = dat, family = binomial())$fitted.values
    dat$pp1 <- ps / pmax(1 - ps, 1e-8)
  }
  
  ## Exact finite-sample truth from generated potential outcomes.
  D_A_sample <- mean(dat$Y1[dat$R == 1] - dat$Y0[dat$R == 1])
  D_RoW_sample <- mean(dat$Y1[dat$R == 0] - dat$Y0[dat$R == 0])
  p_A <- n_A / N
  D_All_sample <- mean(dat$Y1 - dat$Y0)
  
  ## Model-level benchmark based on actual generated potential-outcome effects.
  # tau_model <- dat$Y1 - dat$Y0
  # D_A_model <- mean(tau_model[dat$R == 1])
  # D_RoW_model <- mean(tau_model[dat$R == 0])
  # D_All_model <- mean(tau_model)
  
  tau_model <- dat$tau_true
  D_A_model <- mean(tau_model[dat$R == 1])
  D_RoW_model <- mean(tau_model[dat$R == 0])
  D_All_model <- mean(tau_model)
  
  
  b1_shifted_mean <- mean(dat$b1_induced[dat$R == 0 & dat$incompat == 1], na.rm = TRUE)
  b1_shifted_sd   <- sd(dat$b1_induced[dat$R == 0 & dat$incompat == 1], na.rm = TRUE)
  b1_shifted_min  <- min(dat$b1_induced[dat$R == 0 & dat$incompat == 1], na.rm = TRUE)
  b1_shifted_max  <- max(dat$b1_induced[dat$R == 0 & dat$incompat == 1], na.rm = TRUE)
  
  tau_shifted_mean <- mean(dat$tau_true[dat$R == 0 & dat$incompat == 1], na.rm = TRUE)
  tau_compatible_mean <- mean(dat$tau_true[dat$R == 0 & dat$incompat == 0], na.rm = TRUE)
  
  prop_compatible_RoW <- mean(dat$R == 0 & dat$incompat == 0) / mean(dat$R == 0)
  
  list(
    data = dat,
    truth = tibble(
      p_regionA = p_A,
      D_A_sample = D_A_sample,
      D_RoW_sample = D_RoW_sample,
      D_All_sample = D_All_sample,
      r_true_sample = D_A_sample / D_All_sample,
      
      D_A_model = D_A_model,
      D_RoW_model = D_RoW_model,
      D_All_model = D_All_model,
      r_true_model = D_A_model / D_All_model,
      
      # tau_A_target = tau_A,
      # tau_RoW_target = tau_RoW_target,
      # rho_row_A_like_target = rho_row_A_like,
      # b0_target = b0,
      
      prop_compatible_RoW = prop_compatible_RoW,
      tau_compatible_RoW_mean = tau_compatible_mean,
      tau_shifted_RoW_mean = tau_shifted_mean,
      
      b1_shifted_mean = b1_shifted_mean,
      b1_shifted_sd = b1_shifted_sd,
      b1_shifted_min = b1_shifted_min,
      b1_shifted_max = b1_shifted_max
    )
  )
}

############################################################
## 3. Estimators
############################################################

estimate_global_ancova <- function(dat, alpha = 0.025,
                                   global_test = "one_sided_positive") {
  fit <- tryCatch(stats::lm(Y ~ A + R + X1 + X2, data = dat), error = function(e) NULL)
  if (is.null(fit) || !("A" %in% rownames(coef(summary(fit))))) {
    return(tibble::tibble(D_All_hat = NA_real_, se_All = NA_real_, Z_All = NA_real_,
                          p_All = NA_real_, global_success = NA, global_estimator = "ancova"))
  }
  sm <- coef(summary(fit))
  est <- unname(sm["A", "Estimate"])
  se <- unname(sm["A", "Std. Error"])
  z <- est / se
  if (global_test == "one_sided_positive") {
    zcrit <- qnorm(1 - alpha)
    success <- is.finite(z) && z > zcrit
    p_value <- 1 - pnorm(z)
  } else {
    zcrit <- qnorm(1 - alpha / 2)
    success <- is.finite(z) && abs(z) > zcrit && est > 0
    p_value <- 2 * (1 - pnorm(abs(z)))
  }
  tibble::tibble(D_All_hat = est, se_All = se, Z_All = z, p_All = p_value,
                 global_success = success, global_estimator = "ancova")
}

estimate_global_rct_aipw <- function(dat, outcome_formula = Y ~ X1 + X2,
                                     alpha = 0.025,
                                     global_test = "one_sided_positive") {
  pA <- mean(dat$A == 1)
  m1 <- safe_glm_predict(outcome_formula, dat %>% dplyr::filter(A == 1), dat)
  m0 <- safe_glm_predict(outcome_formula, dat %>% dplyr::filter(A == 0), dat)
  d <- with(dat, m1 + A / pA * (Y - m1) - m0 - (1 - A) / (1 - pA) * (Y - m0))
  d <- as_num_vec(d)
  est <- mean(d, na.rm = TRUE)
  se <- safe_se_mean(d)
  z <- est / se
  if (global_test == "one_sided_positive") {
    zcrit <- qnorm(1 - alpha)
    success <- is.finite(z) && z > zcrit
    p_value <- 1 - pnorm(z)
  } else {
    zcrit <- qnorm(1 - alpha / 2)
    success <- is.finite(z) && abs(z) > zcrit && est > 0
    p_value <- 2 * (1 - pnorm(abs(z)))
  }
  tibble::tibble(D_All_hat = est, se_All = se, Z_All = z, p_All = p_value,
                 global_success = success, global_estimator = "aipw")
}

estimate_global_effect <- function(dat, config) {
  if (!is.null(config$global_estimator) && config$global_estimator == "aipw") {
    estimate_global_rct_aipw(dat, outcome_formula = config$outcome_formula,
                             alpha = config$global_alpha,
                             global_test = config$global_test)
  } else {
    estimate_global_ancova(dat, alpha = config$global_alpha,
                           global_test = config$global_test)
  }
}

estimate_apparent_heterogeneity <- function(dat, alpha = 0.10) {
  fit <- tryCatch(stats::lm(Y ~ A * R + X1 + X2, data = dat), error = function(e) NULL)
  if (is.null(fit)) {
    return(tibble::tibble(interaction_hat = NA_real_, interaction_se = NA_real_,
                          interaction_z = NA_real_, interaction_p = NA_real_,
                          interaction_p_lt_010 = NA))
  }
  sm <- coef(summary(fit))
  coef_name <- intersect(c("A:R", "R:A"), rownames(sm))[1]
  if (is.na(coef_name)) {
    return(tibble::tibble(interaction_hat = NA_real_, interaction_se = NA_real_,
                          interaction_z = NA_real_, interaction_p = NA_real_,
                          interaction_p_lt_010 = NA))
  }
  est <- unname(sm[coef_name, "Estimate"])
  se <- unname(sm[coef_name, "Std. Error"])
  z <- est / se
  p <- 2 * (1 - pnorm(abs(z)))
  tibble::tibble(interaction_hat = est, interaction_se = se,
                 interaction_z = z, interaction_p = p,
                 interaction_p_lt_010 = is.finite(p) && p < alpha)
}

# conformal_pvalues <- function(dat, a, cv_fold = 10,
#                               conformal_formula = Y ~ X1 + X2) {
#   #id_rc <- which(dat$R == 1)
#   id_rc <- which(dat$R == 1 & dat$A == a)
#   id_test <- which(dat$R == 0 & dat$A == a)
#   if (length(id_test) == 0 || length(id_rc) < cv_fold) {
#     return(list(id_test = id_test, p_cf = rep(1, length(id_test))))
#   }
#   y <- dat$Y
#   fold_id <- sample(rep(seq_len(cv_fold), length.out = length(id_rc)))
#   compare_mat <- matrix(NA_real_, nrow = length(id_test), ncol = cv_fold)
#   for (k in seq_len(cv_fold)) {
#     id_cal <- id_rc[fold_id == k]
#     id_train <- setdiff(id_rc, id_cal)
#     id_pred <- c(id_test, id_cal)
#     #fit <- tryCatch(lm(Y ~ X1 + X2, data = dat[id_train, ]), error = function(e) NULL)
#     fit <- tryCatch(lm(conformal_formula, data = dat[id_train, ]), error = function(e) NULL)
#     if (is.null(fit)) {
#       yhat <- rep(mean(dat$Y[id_train], na.rm = TRUE), length(id_pred))
#     } else {
#       yhat <- as.numeric(predict(fit, newdata = dat[id_pred, ]))
#     }
#     score <- abs(yhat - y[id_pred])
#     score_test <- head(score, length(id_test))
#     score_cal <- tail(score, length(id_cal))
#     compare_mat[, k] <- vapply(score_test, function(st) sum(score_cal >= st), numeric(1))
#   }
#   p_cf <- (rowSums(compare_mat, na.rm = TRUE) + 1) / (length(id_rc) + 1)
#   list(id_test = id_test, p_cf = p_cf)
# }

conformal_pvalues <- function(dat, a, cv_fold = 10,
                              conformal_score = "residual",
                              conformal_formula = Y ~ X1 + X2,
                              alpha_cqr = 0.10) {
  id_rc <- which(dat$R == 1 & dat$A == a)
  id_test <- which(dat$R == 0 & dat$A == a)
  
  if (length(id_test) == 0 || length(id_rc) < cv_fold) {
    return(list(id_test = id_test, p_cf = rep(1, length(id_test))))
  }
  
  conformal_score <- match.arg(conformal_score, c("residual", "cqr"))
  
  fold_id <- sample(rep(seq_len(cv_fold), length.out = length(id_rc)))
  compare_mat <- matrix(NA_real_, nrow = length(id_test), ncol = cv_fold)
  
  for (k in seq_len(cv_fold)) {
    id_cal <- id_rc[fold_id == k]
    id_train <- setdiff(id_rc, id_cal)
    id_pred <- c(id_test, id_cal)
    
    if (conformal_score == "residual") {
      fit <- tryCatch(
        stats::lm(conformal_formula, data = dat[id_train, ]),
        error = function(e) NULL
      )
      
      if (is.null(fit)) {
        yhat <- rep(mean(dat$Y[id_train], na.rm = TRUE), length(id_pred))
      } else {
        yhat <- tryCatch(
          as.numeric(predict(fit, newdata = dat[id_pred, ])),
          error = function(e) rep(mean(dat$Y[id_train], na.rm = TRUE), length(id_pred))
        )
      }
      
      score <- abs(dat$Y[id_pred] - yhat)
    }
    
    if (conformal_score == "cqr") {
      tau_lo <- alpha_cqr / 2
      tau_hi <- 1 - alpha_cqr / 2
      
      fit_lo <- tryCatch(
        quantreg::rq(conformal_formula, data = dat[id_train, ], tau = tau_lo),
        error = function(e) NULL
      )
      
      fit_hi <- tryCatch(
        quantreg::rq(conformal_formula, data = dat[id_train, ], tau = tau_hi),
        error = function(e) NULL
      )
      
      y_train <- dat$Y[id_train]
      
      if (is.null(fit_lo) || is.null(fit_hi)) {
        qlo <- rep(as.numeric(stats::quantile(y_train, tau_lo, na.rm = TRUE)), length(id_pred))
        qhi <- rep(as.numeric(stats::quantile(y_train, tau_hi, na.rm = TRUE)), length(id_pred))
      } else {
        qlo <- tryCatch(
          as.numeric(predict(fit_lo, newdata = dat[id_pred, ])),
          error = function(e) rep(as.numeric(stats::quantile(y_train, tau_lo, na.rm = TRUE)), length(id_pred))
        )
        
        qhi <- tryCatch(
          as.numeric(predict(fit_hi, newdata = dat[id_pred, ])),
          error = function(e) rep(as.numeric(stats::quantile(y_train, tau_hi, na.rm = TRUE)), length(id_pred))
        )
      }
      
      q_lower <- pmin(qlo, qhi)
      q_upper <- pmax(qlo, qhi)
      y_pred <- dat$Y[id_pred]
      
      ## CQR nonconformity score.
      ## Negative or small score means inside/near interval.
      ## Large positive score means outside interval.
      score <- pmax(q_lower - y_pred, y_pred - q_upper)
    }
    
    score_test <- head(score, length(id_test))
    score_cal <- tail(score, length(id_cal))
    
    compare_mat[, k] <- vapply(
      score_test,
      function(st) sum(score_cal >= st),
      numeric(1)
    )
  }
  
  p_cf <- (rowSums(compare_mat, na.rm = TRUE) + 1) / (length(id_rc) + 1)
  
  list(id_test = id_test, p_cf = p_cf)
}

get_qhat <- function(dat_use, qhat_method) {
  if (qhat_method == "none") {
    rep(1, nrow(dat_use))
  } else if (qhat_method == "pS_true") {
    dat_use$pp1 / pmax(dat_use$pp0, 1e-8)
  } else if (qhat_method == "pS_est") {
    ps <- tryCatch(glm(R ~ X1 + X2, data = dat_use, family = binomial())$fitted.values,
                   error = function(e) rep(mean(dat_use$R), nrow(dat_use)))
    ps / pmax(1 - ps, 1e-8)
  } else {
    stop("Unknown qhat_method")
  }
}

estimate_theta_arm <- function(dat, a, gamma, method,
                               outcome_formula = Y ~ X1 + X2,
                               qhat_method = "pS_est",
                               use_variance_ratio = TRUE,
                               cv_fold = 10,
                               min_selected = 5,
                               conformal_score = "residual",
                               conformal_formula = Y ~ X1 + X2,
                               alpha_cqr = 0.10) {
  stopifnot(method %in% c("NB", "FB", "CSB"))
  n_R <- sum(dat$R == 1)
  p_arm_R <- mean(dat$A[dat$R == 1] == a)
  
  idx_row_arm <- which(dat$R == 0 & dat$A == a)
  selected_row_arm <- integer(0)
  p_cf <- rep(NA_real_, length(idx_row_arm))
  
  if (method == "FB") {
    selected_row_arm <- idx_row_arm
    p_cf <- rep(1, length(idx_row_arm))
  } else if (method == "CSB") {
    #cf <- conformal_pvalues(dat, a = a, cv_fold = cv_fold)
    cf <- conformal_pvalues(
      dat,
      a = a,
      cv_fold = cv_fold,
      conformal_score = conformal_score,
      conformal_formula = conformal_formula,
      alpha_cqr = alpha_cqr
    )
    p_cf <- as_num_vec(cf$p_cf)
    selected_row_arm <- as.integer(cf$id_test[which(cf$p_cf >= gamma)])
    if (length(selected_row_arm) < min_selected) selected_row_arm <- integer(0)
  }
  
  idx_use <- c(which(dat$R == 1), selected_row_arm)
  dat_use <- dat[idx_use, , drop = FALSE]
  dat_fit <- dat_use %>% dplyr::filter(A == a)
  m <- safe_glm_predict(outcome_formula, dat_fit, dat_use)
  dat_use$m <- as_num_vec(m)
  
  n_e_sel <- sum(dat_use$R == 0 & dat_use$A == a)
  
  if (n_e_sel < min_selected || method == "NB") {
    dat_R <- dat_use %>% dplyr::filter(R == 1)
    m_R <- safe_glm_predict(outcome_formula, dat_R %>% dplyr::filter(A == a), dat_R)
    d <- with(dat_R, m_R + as.numeric(A == a) / p_arm_R * (Y - m_R))
    d <- as_num_vec(d)
    return(list(
      theta_hat = mean(d, na.rm = TRUE),
      d = d,
      se_theta = safe_se_mean(d),
      n_sel = 0L,
      ess_sel = 0,
      selected_ids = integer(0),
      p_cf = as_num_vec(p_cf)
    ))
  }
  
  dat_use$qhat <- get_qhat(dat_use, qhat_method)
  
  if (use_variance_ratio) {
    res_R <- dat_use %>% dplyr::filter(R == 1, A == a)
    res_E <- dat_use %>% dplyr::filter(R == 0, A == a)
    r_R <- tryCatch(safe_var(residuals(glm(outcome_formula, data = res_R, family = gaussian()))),
                    error = function(e) 1)
    r_E <- tryCatch(safe_var(residuals(glm(outcome_formula, data = res_E, family = gaussian()))),
                    error = function(e) 1)
    r00 <- r_R / r_E
  } else {
    r00 <- 1
  }
  
  winit <- with(dat_use,
                qhat * (R * as.numeric(A == a) + (1 - R) * r00) /
                  pmax(qhat * p_arm_R + r00, 1e-8))
  winit <- as_num_vec(winit)
  w <- winit / sum(winit, na.rm = TRUE) * n_R
  d <- with(dat_use, ((n_R + n_e_sel) / n_R) * (R * m + w * (Y - m)))
  d <- as_num_vec(d)
  
  n_R_arm <- sum(dat_use$R == 1 & dat_use$A == a)
  list(
    theta_hat = mean(d, na.rm = TRUE),
    d = d,
    se_theta = safe_se_mean(d),
    n_sel = as.integer(n_e_sel),
    ess_sel = max(0, ESS(w) - n_R_arm),
    selected_ids = as.integer(selected_row_arm),
    p_cf = as_num_vec(p_cf)
  )
}

original_se_from_arm_outputs <- function(dat, out0, out1) {
  n_rct <- sum(dat$R == 1)
  ids_union <- sort(unique(c(which(dat$R == 1), as_index_vec(out0$selected_ids), as_index_vec(out1$selected_ids))))
  dat_u <- dat[ids_union, , drop = FALSE]
  d0 <- rep(0, nrow(dat_u))
  d1 <- rep(0, nrow(dat_u))
  
  dd0 <- unlist(out0$d)
  dd1 <- unlist(out1$d)
  ids0 <- sort(unique(c(which(dat$R == 1), as_index_vec(out0$selected_ids))))
  ids1 <- sort(unique(c(which(dat$R == 1), as_index_vec(out1$selected_ids))))
  map0 <- match(ids0, ids_union)
  map1 <- match(ids1, ids_union)
  if (length(dd0) == length(map0)) d0[map0] <- nrow(dat_u) / length(dd0) * dd0
  if (length(dd1) == length(map1)) d1[map1] <- nrow(dat_u) / length(dd1) * dd1
  d <- d1 - d0
  dof <- nrow(dat_u)
  se_i <- d - dat_u$R / (n_rct / nrow(dat_u)) * mean(d)
  sqrt(sum(se_i^2, na.rm = TRUE) / dof^2)
}

estimate_region_effect <- function(dat, method, gamma0 = 1, gamma1 = 1,
                                   outcome_formula = Y ~ X1 + X2,
                                   qhat_method = "pS_est",
                                   use_variance_ratio = TRUE,
                                   cv_fold = 10,
                                   min_selected = 5,
                                   se_type = "original",
                                   n_boot = 100,
                                   conformal_score = "residual",
                                   conformal_formula = Y ~ X1 + X2,
                                   alpha_cqr = 0.10) {
  # out0 <- estimate_theta_arm(dat, a = 0, gamma = gamma0, method = method,
  #                            outcome_formula = outcome_formula,
  #                            qhat_method = qhat_method,
  #                            use_variance_ratio = use_variance_ratio,
  #                            cv_fold = cv_fold,
  #                            min_selected = min_selected)
  out0 <- estimate_theta_arm(
    dat, a = 0, gamma = gamma0, method = method,
    outcome_formula = outcome_formula,
    qhat_method = qhat_method,
    use_variance_ratio = use_variance_ratio,
    cv_fold = cv_fold,
    min_selected = min_selected,
    conformal_score = conformal_score,
    conformal_formula = conformal_formula,
    alpha_cqr = alpha_cqr
  )
  # out1 <- estimate_theta_arm(dat, a = 1, gamma = gamma1, method = method,
  #                            outcome_formula = outcome_formula,
  #                            qhat_method = qhat_method,
  #                            use_variance_ratio = use_variance_ratio,
  #                            cv_fold = cv_fold,
  #                            min_selected = min_selected)
  out1 <- estimate_theta_arm(
    dat, a = 1, gamma = gamma1, method = method,
    outcome_formula = outcome_formula,
    qhat_method = qhat_method,
    use_variance_ratio = use_variance_ratio,
    cv_fold = cv_fold,
    min_selected = min_selected,
    conformal_score = conformal_score,
    conformal_formula = conformal_formula,
    alpha_cqr = alpha_cqr
  )
  est <- as.numeric(out1$theta_hat - out0$theta_hat)[1]
  se <- NA_real_
  
  if (se_type == "original") {
    se <- tryCatch(original_se_from_arm_outputs(dat, out0, out1), error = function(e) NA_real_)
    if (!is.finite(se) || se <= 0) se_type <- "arm_pseudo"
  }
  if (se_type == "arm_pseudo") {
    d0 <- as_num_vec(out0$d)
    d1 <- as_num_vec(out1$d)
    se <- sqrt(safe_var(d1) / length(d1) + safe_var(d0) / length(d0))
  }
  if (se_type == "bootstrap") {
    boot_est <- replicate(n_boot, {
      boot_dat <- dat %>%
        dplyr::group_by(R, A) %>%
        dplyr::slice_sample(prop = 1, replace = TRUE) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(id = dplyr::row_number())
      tryCatch({
        # estimate_region_effect(boot_dat, method = method, gamma0 = gamma0, gamma1 = gamma1,
        #                        outcome_formula = outcome_formula, qhat_method = qhat_method,
        #                        use_variance_ratio = use_variance_ratio, cv_fold = cv_fold,
        #                        min_selected = min_selected, se_type = "none")$D_A_hat
        estimate_region_effect(
          boot_dat, method = method,
          gamma0 = gamma0, gamma1 = gamma1,
          outcome_formula = outcome_formula,
          qhat_method = qhat_method,
          use_variance_ratio = use_variance_ratio,
          cv_fold = cv_fold,
          min_selected = min_selected,
          se_type = "none",
          conformal_score = conformal_score,
          conformal_formula = conformal_formula,
          alpha_cqr = alpha_cqr
        )$D_A_hat
      }, error = function(e) NA_real_)
    })
    se <- sd(boot_est, na.rm = TRUE)
  }
  if (se_type == "none") se <- NA_real_
  
  p_value <- if (is.finite(se) && se > 0) 2 * (1 - pnorm(abs(est / se))) else NA_real_
  ci_l <- if (is.finite(se)) est - qnorm(0.975) * se else NA_real_
  ci_u <- if (is.finite(se)) est + qnorm(0.975) * se else NA_real_
  ci_width <- if (is.finite(ci_l) && is.finite(ci_u)) ci_u - ci_l else NA_real_
  
  tibble::tibble(
    method = method,
    D_A_hat = est,
    se_A = se,
    ci_l = ci_l,
    ci_u = ci_u,
    ci_width_A = ci_width,
    p_region = p_value,
    gamma0 = gamma0,
    gamma1 = gamma1,
    n_sel_c = out0$n_sel,
    n_sel_t = out1$n_sel,
    n_sel = out0$n_sel + out1$n_sel,
    ess_sel_c = out0$ess_sel,
    ess_sel_t = out1$ess_sel,
    ess_sel = out0$ess_sel + out1$ess_sel,
    selected_ids_c = list(as.integer(out0$selected_ids)),
    selected_ids_t = list(as.integer(out1$selected_ids))
  )
}

# estimate_region_effect_naive_pool <- function(dat,
#                                               outcome_formula = Y ~ A + X1 + X2) {
#   ## Naive full borrowing.
#   ## Fits one pooled outcome model ignoring region.
#   ## This is intentionally naive and should be biased for D_A when the pooled
#   ## treatment effect differs from the Region A effect.
#   fit <- tryCatch(stats::lm(outcome_formula, data = dat), error = function(e) NULL)
#   
#   if (is.null(fit) || !("A" %in% rownames(coef(summary(fit))))) {
#     return(tibble::tibble(
#       method = "FB_naive_pool",
#       D_A_hat = NA_real_,
#       se_A = NA_real_,
#       ci_l = NA_real_,
#       ci_u = NA_real_,
#       ci_width_A = NA_real_,
#       p_region = NA_real_,
#       gamma0 = NA_real_,
#       gamma1 = NA_real_,
#       n_sel_c = sum(dat$R == 0 & dat$A == 0),
#       n_sel_t = sum(dat$R == 0 & dat$A == 1),
#       n_sel = sum(dat$R == 0),
#       ess_sel_c = NA_real_,
#       ess_sel_t = NA_real_,
#       ess_sel = NA_real_,
#       selected_ids_c = list(as.integer(which(dat$R == 0 & dat$A == 0))),
#       selected_ids_t = list(as.integer(which(dat$R == 0 & dat$A == 1)))
#     ))
#   }
#   
#   sm <- coef(summary(fit))
#   est <- unname(sm["A", "Estimate"])
#   se <- unname(sm["A", "Std. Error"])
#   ci_l <- est - qnorm(0.975) * se
#   ci_u <- est + qnorm(0.975) * se
#   p_value <- 2 * (1 - pnorm(abs(est / se)))
#   
#   tibble::tibble(
#     method = "FB_naive_pool",
#     D_A_hat = est,
#     se_A = se,
#     ci_l = ci_l,
#     ci_u = ci_u,
#     ci_width_A = ci_u - ci_l,
#     p_region = p_value,
#     gamma0 = NA_real_,
#     gamma1 = NA_real_,
#     n_sel_c = sum(dat$R == 0 & dat$A == 0),
#     n_sel_t = sum(dat$R == 0 & dat$A == 1),
#     n_sel = sum(dat$R == 0),
#     ess_sel_c = NA_real_,
#     ess_sel_t = NA_real_,
#     ess_sel = NA_real_,
#     selected_ids_c = list(as.integer(which(dat$R == 0 & dat$A == 0))),
#     selected_ids_t = list(as.integer(which(dat$R == 0 & dat$A == 1)))
#   )
# }

estimate_region_effect_naive_pool <- function(dat) {
  ## Naive full borrowing:
  ## ignore region and covariates, borrow everyone,
  ## use crude treated-control mean difference.
  
  y1 <- dat$Y[dat$A == 1]
  y0 <- dat$Y[dat$A == 0]
  
  est <- mean(y1, na.rm = TRUE) - mean(y0, na.rm = TRUE)
  
  se <- sqrt(
    var(y1, na.rm = TRUE) / length(y1) +
      var(y0, na.rm = TRUE) / length(y0)
  )
  
  ci_l <- est - qnorm(0.975) * se
  ci_u <- est + qnorm(0.975) * se
  p_value <- 2 * (1 - pnorm(abs(est / se)))
  
  tibble::tibble(
    method = "FB_naive_pool",
    D_A_hat = est,
    se_A = se,
    ci_l = ci_l,
    ci_u = ci_u,
    ci_width_A = ci_u - ci_l,
    p_region = p_value,
    gamma0 = NA_real_,
    gamma1 = NA_real_,
    n_sel_c = sum(dat$R == 0 & dat$A == 0),
    n_sel_t = sum(dat$R == 0 & dat$A == 1),
    n_sel = sum(dat$R == 0),
    ess_sel_c = NA_real_,
    ess_sel_t = NA_real_,
    ess_sel = NA_real_,
    selected_ids_c = list(as.integer(which(dat$R == 0 & dat$A == 0))),
    selected_ids_t = list(as.integer(which(dat$R == 0 & dat$A == 1)))
  )
}
############################################################
## 4. Gamma search options
############################################################

choose_gamma_bootstrap_arm <- function(dat, gamma_grid, n_rep_gamma,
                                       outcome_formula, qhat_method,
                                       use_variance_ratio, cv_fold, min_selected,
                                       conformal_score = "residual",
                                       conformal_formula = Y ~ X1 + X2,
                                       alpha_cqr = 0.10,
                                       parallel = FALSE, n_cores = 1) {
  gamma_grid <- sort(unique(c(gamma_grid, 1)))
  
  choose_for_arm <- function(a) {
    id_nb <- which(gamma_grid == 1)
    est_one <- map_dbl(gamma_grid, function(g) {
      estimate_theta_arm(
        dat, a = a, gamma = g, method = "CSB",
        outcome_formula = outcome_formula,
        qhat_method = qhat_method,
        use_variance_ratio = use_variance_ratio,
        cv_fold = cv_fold,
        min_selected = min_selected,
        conformal_score = conformal_score,
        conformal_formula = conformal_formula,
        alpha_cqr = alpha_cqr
      )$theta_hat
    })
    dat_R <- dat %>% filter(R == 1)
    dat_Ea <- dat %>% filter(R == 0, A == a)
    
    get_boot <- function(b) {
      dat_R_boot <- dat_R %>% group_by(A) %>% slice_sample(prop = 1, replace = TRUE) %>% ungroup()
      dat_boot <- bind_rows(dat_R_boot, dat_Ea) %>% mutate(id = row_number())
      map_dbl(gamma_grid, function(g) {
        tryCatch(
          estimate_theta_arm(
            dat_boot, a = a, gamma = g, method = "CSB",
            outcome_formula = outcome_formula,
            qhat_method = qhat_method,
            use_variance_ratio = use_variance_ratio,
            cv_fold = cv_fold,
            min_selected = min_selected,
            conformal_score = conformal_score,
            conformal_formula = conformal_formula,
            alpha_cqr = alpha_cqr
          )$theta_hat,
          error = function(e) NA_real_
        )
      })
    }
    boot_list <- if (parallel) {
      parallel::mclapply(seq_len(n_rep_gamma), get_boot, mc.cores = n_cores)
    } else {
      lapply(seq_len(n_rep_gamma), get_boot)
    }
    boot_mat <- do.call(cbind, boot_list)
    nb_boot <- boot_mat[id_nb, ]
    mse_hat <- map_dbl(seq_along(gamma_grid), function(j) {
      var_hat <- var(boot_mat[j, ], na.rm = TRUE)
      if (gamma_grid[j] == 1) {
        bias2_hat <- 0
      } else {
        bias2_hat <- max((est_one[j] - est_one[id_nb])^2 - var(boot_mat[j, ] - nb_boot, na.rm = TRUE), 0)
      }
      bias2_hat + var_hat
    })
    valid <- which(is.finite(mse_hat))
    if (length(valid) == 0) return(1)
    gamma_grid[valid[which.min(mse_hat[valid])]]
  }
  
  c(gamma0 = choose_for_arm(0), gamma1 = choose_for_arm(1), gamma_common = NA_real_)
}

choose_gamma_fast_arm <- function(dat, gamma_grid, outcome_formula, qhat_method,
                                  use_variance_ratio, cv_fold, min_selected,
                                  conformal_score = "residual",
                                  conformal_formula = Y ~ X1 + X2,
                                  alpha_cqr = 0.10) {
  gamma_grid <- sort(unique(c(gamma_grid, 1)))
  choose_for_arm <- function(a) {
    est <- map_dfr(gamma_grid, function(g) {
      tmp <- tryCatch(
        estimate_theta_arm(
          dat, a = a, gamma = g, method = "CSB",
          outcome_formula = outcome_formula,
          qhat_method = qhat_method,
          use_variance_ratio = use_variance_ratio,
          cv_fold = cv_fold,
          min_selected = min_selected,
          conformal_score = conformal_score,
          conformal_formula = conformal_formula,
          alpha_cqr = alpha_cqr
        ),
        error = function(e) NULL
      )
      if (is.null(tmp)) tibble(gamma = g, theta = NA_real_, se = NA_real_)
      else tibble(gamma = g, theta = tmp$theta_hat, se = tmp$se_theta)
    })
    nb_theta <- est$theta[est$gamma == 1][1]
    if (!is.finite(nb_theta)) return(1)
    est <- est %>% mutate(bias = theta - nb_theta, mse = bias^2 + se^2)
    valid <- which(is.finite(est$mse))
    if (length(valid) == 0) return(1)
    est$gamma[valid[which.min(est$mse[valid])]]
  }
  c(gamma0 = choose_for_arm(0), gamma1 = choose_for_arm(1), gamma_common = NA_real_)
}

choose_gamma_fast_effect <- function(dat, gamma_grid, outcome_formula, qhat_method,
                                     use_variance_ratio, cv_fold, min_selected,
                                     se_type = "original",
                                     conformal_score = "residual",
                                     conformal_formula = Y ~ X1 + X2,
                                     alpha_cqr = 0.10) {
  gamma_grid <- sort(unique(c(gamma_grid, 1)))
  est <- map_dfr(gamma_grid, function(g) {
    tmp <- tryCatch(
      estimate_region_effect(
        dat, method = "CSB",
        gamma0 = g, gamma1 = g,
        outcome_formula = outcome_formula,
        qhat_method = qhat_method,
        use_variance_ratio = use_variance_ratio,
        cv_fold = cv_fold,
        min_selected = min_selected,
        se_type = se_type,
        conformal_score = conformal_score,
        conformal_formula = conformal_formula,
        alpha_cqr = alpha_cqr
      ),
      error = function(e) NULL
    )
    if (is.null(tmp)) tibble(gamma = g, est = NA_real_, se = NA_real_)
    else tibble(gamma = g, est = tmp$D_A_hat, se = tmp$se_A)
  })
  nb_est <- est$est[est$gamma == 1][1]
  if (!is.finite(nb_est)) return(c(gamma0 = 1, gamma1 = 1, gamma_common = 1))
  est <- est %>% mutate(bias = est - nb_est, mse = bias^2 + se^2)
  valid <- which(is.finite(est$mse))
  if (length(valid) == 0) return(c(gamma0 = 1, gamma1 = 1, gamma_common = 1))
  g <- est$gamma[valid[which.min(est$mse[valid])]]
  c(gamma0 = g, gamma1 = g, gamma_common = g)
}

# choose_gamma <- function(dat, config) {
#   if (config$gamma_strategy == "fixed") {
#     return(c(gamma0 = config$fixed_gamma0, gamma1 = config$fixed_gamma1, gamma_common = NA_real_))
#   }
#   if (config$gamma_strategy == "bootstrap_arm") {
#     return(choose_gamma_bootstrap_arm(dat, config$gamma_grid, config$n_rep_gamma,
#                                       config$outcome_formula, config$qhat_method,
#                                       config$use_variance_ratio, config$cv_fold,
#                                       config$min_selected_per_arm,
#                                       parallel = config$parallel_gamma,
#                                       n_cores = config$n_cores_gamma))
#   }
#   if (config$gamma_strategy == "fast_arm") {
#     return(choose_gamma_fast_arm(dat, config$gamma_grid, config$outcome_formula,
#                                  config$qhat_method, config$use_variance_ratio,
#                                  config$cv_fold, config$min_selected_per_arm))
#   }
#   if (config$gamma_strategy == "fast_effect") {
#     return(choose_gamma_fast_effect(dat, config$gamma_grid, config$outcome_formula,
#                                     config$qhat_method, config$use_variance_ratio,
#                                     config$cv_fold, config$min_selected_per_arm,
#                                     se_type = config$region_se_type))
#   }
#   stop("Unknown gamma_strategy")
# }
choose_gamma <- function(dat, config) {
  if (config$gamma_strategy == "fixed") {
    return(c(
      gamma0 = config$fixed_gamma0,
      gamma1 = config$fixed_gamma1,
      gamma_common = NA_real_
    ))
  }
  
  if (config$gamma_strategy == "bootstrap_arm") {
    return(choose_gamma_bootstrap_arm(
      dat, config$gamma_grid, config$n_rep_gamma,
      config$outcome_formula, config$qhat_method,
      config$use_variance_ratio, config$cv_fold,
      config$min_selected_per_arm,
      conformal_score = config$conformal_score,
      conformal_formula = config$conformal_formula,
      alpha_cqr = config$alpha_cqr,
      parallel = config$parallel_gamma,
      n_cores = config$n_cores_gamma
    ))
  }
  
  if (config$gamma_strategy == "fast_arm") {
    return(choose_gamma_fast_arm(
      dat, config$gamma_grid, config$outcome_formula,
      config$qhat_method, config$use_variance_ratio,
      config$cv_fold, config$min_selected_per_arm,
      conformal_score = config$conformal_score,
      conformal_formula = config$conformal_formula,
      alpha_cqr = config$alpha_cqr
    ))
  }
  
  if (config$gamma_strategy == "fast_effect") {
    return(choose_gamma_fast_effect(
      dat, config$gamma_grid, config$outcome_formula,
      config$qhat_method, config$use_variance_ratio,
      config$cv_fold, config$min_selected_per_arm,
      se_type = config$region_se_type,
      conformal_score = config$conformal_score,
      conformal_formula = config$conformal_formula,
      alpha_cqr = config$alpha_cqr
    ))
  }
  
  stop("Unknown gamma_strategy")
}
############################################################
## 5. Fisher randomization test
############################################################

frt_region_effect <- function(dat, method, observed_est, gamma0, gamma1, config) {
  if (!config$run_frt) {
    return(tibble(frt_p = NA_real_, frt_reject = NA, frt_n = 0))
  }
  
  ## FRT is only implemented for NB, FB, and CSB here.
  if (method == "FB_naive_pool") {
    return(tibble(frt_p = NA_real_, frt_reject = NA, frt_n = 0))
  }
  
  T_obs <- observed_est
  B <- config$n_frt
  T_perm <- rep(NA_real_, B)
  
  for (b in seq_len(B)) {
    dat_b <- reassign_treatment(dat, randomization = config$randomization,
                                p_treat = config$p_treat, target_only = TRUE)
    g0 <- gamma0
    g1 <- gamma1
    if (method == "CSB" && config$frt_reselect_csb && !config$frt_use_fixed_gamma) {
      gam_b <- choose_gamma(dat_b, config)
      g0 <- unname(gam_b["gamma0"])
      g1 <- unname(gam_b["gamma1"])
    }
    tmp <- tryCatch(
      estimate_region_effect(
        dat_b, method = method,
        gamma0 = g0, gamma1 = g1,
        outcome_formula = config$outcome_formula,
        qhat_method = config$qhat_method,
        use_variance_ratio = config$use_variance_ratio,
        cv_fold = config$cv_fold,
        min_selected = config$min_selected_per_arm,
        se_type = "none",
        conformal_score = config$conformal_score,
        conformal_formula = config$conformal_formula,
        alpha_cqr = config$alpha_cqr
      )$D_A_hat,
      error = function(e) NA_real_
    )
    T_perm[b] <- tmp
  }
  T_perm <- T_perm[is.finite(T_perm)]
  if (length(T_perm) == 0) return(tibble(frt_p = NA_real_, frt_reject = NA, frt_n = 0))
  
  if (config$frt_test == "one_sided_positive") {
    p <- (sum(T_perm >= T_obs) + 1) / (length(T_perm) + 1)
  } else {
    p <- (sum(abs(T_perm) >= abs(T_obs)) + 1) / (length(T_perm) + 1)
  }
  tibble(frt_p = p, frt_reject = p < config$frt_alpha, frt_n = length(T_perm))
}

############################################################
## 6. One replicate and simulation runner
############################################################

run_one_replicate <- function(config, scenario_row, rep_id) {
  n_A <- scenario_row$n_A
  N <- scenario_row$N
  sigma_A <- ifelse(scenario_row$scenario == "S8_var_hetero",
                    config$sigma_A_var_hetero, config$sigma_A)
  
  gen <- generate_trial(
    n_A = n_A,
    N = N,
    covariate_scenario = scenario_row$covariate_scenario,
    tau_A = scenario_row$tau_A,
    tau_RoW_target = scenario_row$tau_RoW_target,
    eta1 = scenario_row$eta1,
    eta2 = scenario_row$eta2,
    rho_row_A_like = scenario_row$rho_row_A_like,
    b0 = scenario_row$b0,
    alpha1 = config$alpha1,
    alpha2 = config$alpha2,
    beta_y0 = config$beta_y0,
    sigma_A = sigma_A,
    sigma_RoW = config$sigma_RoW,
    randomization = config$randomization,
    p_treat = config$p_treat,
    qhat_method = config$qhat_method
  )
  dat <- gen$data
  truth <- gen$truth
  
  global <- estimate_global_effect(dat, config)
  hetero <- estimate_apparent_heterogeneity(dat, alpha = config$interaction_alpha)
  
  gam <- choose_gamma(dat, config)
  gamma0 <- unname(gam["gamma0"])
  gamma1 <- unname(gam["gamma1"])
  gamma_common <- unname(gam["gamma_common"])
  
  method_res <- bind_rows(
    estimate_region_effect(
      dat, "NB", gamma0 = 1, gamma1 = 1,
      outcome_formula = config$outcome_formula,
      qhat_method = config$qhat_method,
      use_variance_ratio = config$use_variance_ratio,
      cv_fold = config$cv_fold,
      min_selected = config$min_selected_per_arm,
      se_type = config$region_se_type,
      n_boot = config$n_boot,
      conformal_score = config$conformal_score,
      conformal_formula = config$conformal_formula,
      alpha_cqr = config$alpha_cqr
    ),
    estimate_region_effect(
      dat, "FB", gamma0 = 0, gamma1 = 0,
      outcome_formula = config$outcome_formula,
      qhat_method = config$qhat_method,
      use_variance_ratio = config$use_variance_ratio,
      cv_fold = config$cv_fold,
      min_selected = config$min_selected_per_arm,
      se_type = config$region_se_type,
      n_boot = config$n_boot,
      conformal_score = config$conformal_score,
      conformal_formula = config$conformal_formula,
      alpha_cqr = config$alpha_cqr
    ), 
    estimate_region_effect_naive_pool(dat),
    estimate_region_effect(
      dat, "CSB", gamma0 = gamma0, gamma1 = gamma1,
      outcome_formula = config$outcome_formula,
      qhat_method = config$qhat_method,
      use_variance_ratio = config$use_variance_ratio,
      cv_fold = config$cv_fold,
      min_selected = config$min_selected_per_arm,
      se_type = config$region_se_type,
      n_boot = config$n_boot,
      conformal_score = config$conformal_score,
      conformal_formula = config$conformal_formula,
      alpha_cqr = config$alpha_cqr
    )
  ) %>% mutate(gamma_common = gamma_common)
  
  if (config$run_frt) {
    set.seed(config$seed + config$frt_seed_offset + scenario_row$scenario_id * 10000 + rep_id)
    frt_res <- pmap_dfr(method_res %>% dplyr::select(method, D_A_hat, gamma0, gamma1),
                        function(method, D_A_hat, gamma0, gamma1) {
                          frt_region_effect(dat, method, observed_est = D_A_hat,
                                            gamma0 = gamma0, gamma1 = gamma1, config = config)
                        })
    method_res <- bind_cols(method_res, frt_res)
  } else {
    method_res <- method_res %>% mutate(frt_p = NA_real_, frt_reject = NA, frt_n = 0)
  }
  
  global_rep <- repeat_one_row(global, nrow(method_res))
  hetero_rep <- repeat_one_row(hetero, nrow(method_res))
  truth_rep <- repeat_one_row(truth, nrow(method_res))
  scen_rep <- repeat_one_row(scenario_row, nrow(method_res))
  
  out <- method_res %>%
    bind_cols(global_rep) %>%
    bind_cols(hetero_rep) %>%
    bind_cols(truth_rep) %>%
    mutate(
      rep_id = rep_id,
      ratio_A_All = D_A_hat / D_All_hat,
      bias_sample = D_A_hat - D_A_sample,
      bias_model = D_A_hat - D_A_model,
      sqerr_sample = bias_sample^2,
      sqerr_model = bias_model^2,
      cover_sample = ifelse(is.finite(se_A), D_A_sample >= ci_l & D_A_sample <= ci_u, NA),
      cover_model = ifelse(is.finite(se_A), D_A_model >= ci_l & D_A_model <= ci_u, NA),
      reject_region_two_sided = ifelse(is.finite(p_region), p_region < 0.05, NA),
      # selected_incompat_t = map_int(selected_ids_t, ~ {idx <- as_index_vec(.x); sum(dat$incompat[idx] == 1, na.rm = TRUE)}),
      # selected_incompat_c = map_int(selected_ids_c, ~ {idx <- as_index_vec(.x); sum(dat$incompat[idx] == 1, na.rm = TRUE)}),
      # selected_incompat = selected_incompat_t + selected_incompat_c,
      # selected_compat = n_sel - selected_incompat
      
      ## Selected sample size by arm
      selected_n_t = n_sel_t,
      selected_n_c = n_sel_c,
      
      ## Latent incompatible selected subjects by arm
      ## This uses the original incompat indicator.
      selected_incompat_t = map_int(selected_ids_t, ~ {
        idx <- as_index_vec(.x)
        sum(dat$incompat[idx] == 1, na.rm = TRUE)
      }),
      selected_incompat_c = map_int(selected_ids_c, ~ {
        idx <- as_index_vec(.x)
        sum(dat$incompat[idx] == 1, na.rm = TRUE)
      }),
      selected_incompat = selected_incompat_t + selected_incompat_c,
      
      ## Really biased selected subjects by observed-arm shift
      ## This handles b0 = 0 or b1 = 0.
      selected_biased_t = map_int(selected_ids_t, ~ {
        idx <- as_index_vec(.x)
        sum(dat$biased_observed[idx] == 1, na.rm = TRUE)
      }),
      selected_biased_c = map_int(selected_ids_c, ~ {
        idx <- as_index_vec(.x)
        sum(dat$biased_observed[idx] == 1, na.rm = TRUE)
      }),
      selected_biased = selected_biased_t + selected_biased_c,
      
      ## Compatible selected subjects by observed-arm bias definition
      selected_compat_t = selected_n_t - selected_biased_t,
      selected_compat_c = selected_n_c - selected_biased_c,
      selected_compat = selected_compat_t + selected_compat_c
    )
  
  bind_cols(scen_rep, out)
}


run_one_replicate_safe <- function(config, scenario_row, rep_id) {
  
  ## Reproducible seed for each replicate.
  ## This is important for parallel computing.
  scenario_id <- scenario_row$scenario_id[1]
  set.seed(config$seed + scenario_id * 100000 + rep_id)
  
  out <- tryCatch(
    {
      run_one_replicate(
        config = config,
        scenario_row = scenario_row,
        rep_id = rep_id
      )
    },
    error = function(e) {
      warning(
        sprintf(
          "Scenario %s replicate %s failed: %s",
          scenario_id,
          rep_id,
          e$message
        )
      )
      NULL
    }
  )
  
  out
}


# run_simulation_parallel_batches <- function(
#     config,
#     scenario_grid = NULL,
#     n_cores = 10,
#     batch_size = 10,
#     batch_dir = NULL,
#     resume = TRUE
# ) {
#   
#   if (is.null(scenario_grid)) {
#     scenario_grid <- build_scenario_grid(config)
#   }
#   
#   if (is.null(batch_dir)) {
#     batch_dir <- file.path(dirname(config$out_file), "parallel_batches")
#   }
#   
#   dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)
#   
#   all_batch_files <- character(0)
#   
#   for (s in seq_len(nrow(scenario_grid))) {
#     
#     scenario_row <- scenario_grid[s, , drop = FALSE]
#     
#     cat("============================================================\n")
#     cat("Scenario", s, "of", nrow(scenario_grid), "\n")
#     cat("============================================================\n")
#     
#     rep_ids_all <- seq_len(config$n_rep)
#     batch_id <- ceiling(rep_ids_all / batch_size)
#     batch_list <- split(rep_ids_all, batch_id)
#     
#     for (b in seq_along(batch_list)) {
#       
#       rep_ids <- batch_list[[b]]
#       
#       batch_file <- file.path(
#         batch_dir,
#         sprintf(
#           "batch_results__scenario_%03d__batch_%04d__reps_%04d_to_%04d.rds",
#           s,
#           b,
#           min(rep_ids),
#           max(rep_ids)
#         )
#       )
#       
#       all_batch_files <- c(all_batch_files, batch_file)
#       
#       if (resume && file.exists(batch_file)) {
#         cat(
#           "Skipping existing batch:",
#           basename(batch_file),
#           "\n"
#         )
#         next
#       }
#       
#       cat(
#         "Running scenario", s,
#         "batch", b,
#         "reps", min(rep_ids), "to", max(rep_ids),
#         "using", n_cores, "cores\n"
#       )
#       
#       if (.Platform$OS.type == "windows" || n_cores <= 1) {
#         
#         batch_results <- lapply(
#           rep_ids,
#           function(r) {
#             run_one_replicate_safe(
#               config = config,
#               scenario_row = scenario_row,
#               rep_id = r
#             )
#           }
#         )
#         
#       } else {
#         
#         batch_results <- parallel::mclapply(
#           rep_ids,
#           function(r) {
#             run_one_replicate_safe(
#               config = config,
#               scenario_row = scenario_row,
#               rep_id = r
#             )
#           },
#           mc.cores = n_cores,
#           mc.preschedule = FALSE
#         )
#       }
#       
#       batch_results <- dplyr::bind_rows(batch_results)
#       
#       saveRDS(
#         list(
#           config = config,
#           scenario_grid = scenario_grid,
#           scenario_id = s,
#           batch_id = b,
#           rep_ids = rep_ids,
#           results = batch_results
#         ),
#         batch_file
#       )
#       
#       cat("Saved:", batch_file, "\n")
#     }
#   }
#   
#   batch_files_existing <- all_batch_files[file.exists(all_batch_files)]
#   
#   cat("============================================================\n")
#   cat("Combining", length(batch_files_existing), "batch files\n")
#   cat("============================================================\n")
#   
#   combined_results <- purrr::map_dfr(
#     batch_files_existing,
#     function(f) {
#       obj <- readRDS(f)
#       obj$results
#     }
#   )
#   
#   saveRDS(
#     list(
#       config = config,
#       scenario_grid = scenario_grid,
#       batch_dir = batch_dir,
#       batch_files = batch_files_existing,
#       results = combined_results
#     ),
#     config$out_file
#   )
#   
#   combined_results
# }

run_simulation_parallel_batches <- function(
    config,
    scenario_grid = NULL,
    n_cores = 10,
    batch_size = 10,
    batch_dir = NULL,
    resume = TRUE
) {
  
  if (is.null(scenario_grid)) {
    scenario_grid <- build_scenario_grid(config)
  }
  
  if (is.null(batch_dir)) {
    batch_dir <- file.path(dirname(config$out_file), "parallel_batches")
  }
  
  dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)
  
  all_batch_files <- character(0)
  
  ## Overall timer
  overall_start <- Sys.time()
  tictoc::tic("Total parallel simulation time")
  
  for (s in seq_len(nrow(scenario_grid))) {
    
    scenario_row <- scenario_grid[s, , drop = FALSE]
    
    rep_ids_all <- seq_len(config$n_rep)
    batch_id <- ceiling(rep_ids_all / batch_size)
    batch_list <- split(rep_ids_all, batch_id)
    n_batches <- length(batch_list)
    
    cat("\n============================================================\n")
    cat("Scenario", s, "of", nrow(scenario_grid), "\n")
    cat("Scenario ID:", scenario_row$scenario_id[1], "\n")
    cat("N:", scenario_row$N[1], "\n")
    cat("p_A:", scenario_row$p_A_design[1], "\n")
    cat("n_A:", scenario_row$n_A[1], "\n")
    cat("Scenario label:", scenario_row$scenario[1], "\n")
    cat("Number of batches:", n_batches, "\n")
    cat("Batch size:", batch_size, "\n")
    cat("Cores:", n_cores, "\n")
    cat("============================================================\n\n")
    
    scenario_start <- Sys.time()
    tictoc::tic(paste0("Scenario ", s, " total time"))
    
    for (b in seq_along(batch_list)) {
      
      rep_ids <- batch_list[[b]]
      
      batch_file <- file.path(
        batch_dir,
        sprintf(
          "batch_results__scenario_%03d__batch_%04d__reps_%04d_to_%04d.rds",
          s,
          b,
          min(rep_ids),
          max(rep_ids)
        )
      )
      
      all_batch_files <- c(all_batch_files, batch_file)
      
      cat("\n------------------------------------------------------------\n")
      cat("Batch", b, "of", n_batches, "\n")
      cat("Scenario", s, "of", nrow(scenario_grid), "\n")
      cat("Replicates:", min(rep_ids), "to", max(rep_ids), "\n")
      cat("Number of reps in this batch:", length(rep_ids), "\n")
      cat("Batch file:", basename(batch_file), "\n")
      cat("Started at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
      cat("------------------------------------------------------------\n")
      
      if (resume && file.exists(batch_file)) {
        cat("Skipping existing batch:", basename(batch_file), "\n")
        next
      }
      
      batch_start <- Sys.time()
      tictoc::tic(paste0("Scenario ", s, " batch ", b, " time"))
      
      if (.Platform$OS.type == "windows" || n_cores <= 1) {
        
        batch_results <- lapply(
          rep_ids,
          function(r) {
            cat("  Running replicate", r, "\n")
            run_one_replicate_safe(
              config = config,
              scenario_row = scenario_row,
              rep_id = r
            )
          }
        )
        
      } else {
        
        batch_results <- parallel::mclapply(
          rep_ids,
          function(r) {
            run_one_replicate_safe(
              config = config,
              scenario_row = scenario_row,
              rep_id = r
            )
          },
          mc.cores = n_cores,
          mc.preschedule = FALSE
        )
      }
      
      batch_results <- dplyr::bind_rows(batch_results)
      
      saveRDS(
        list(
          config = config,
          scenario_grid = scenario_grid,
          scenario_id = s,
          batch_id = b,
          rep_ids = rep_ids,
          batch_start = batch_start,
          batch_end = Sys.time(),
          batch_elapsed_minutes = as.numeric(difftime(Sys.time(), batch_start, units = "mins")),
          results = batch_results
        ),
        batch_file
      )
      
      batch_end <- Sys.time()
      batch_elapsed <- as.numeric(difftime(batch_end, batch_start, units = "mins"))
      
      tictoc::toc()
      
      cat("\nFinished batch", b, "of", n_batches, "\n")
      cat("Elapsed batch time:", round(batch_elapsed, 2), "minutes\n")
      cat("Finished at:", format(batch_end, "%Y-%m-%d %H:%M:%S"), "\n")
      cat("Saved:", batch_file, "\n")
      
      ## Rough remaining-time estimate within this scenario
      completed_batches <- b
      remaining_batches <- n_batches - completed_batches
      
      elapsed_scenario <- as.numeric(difftime(Sys.time(), scenario_start, units = "mins"))
      avg_time_per_batch <- elapsed_scenario / completed_batches
      est_remaining_minutes <- avg_time_per_batch * remaining_batches
      
      cat("Completed batches:", completed_batches, "of", n_batches, "\n")
      cat("Estimated remaining time for this scenario:",
          round(est_remaining_minutes, 2), "minutes\n")
      cat("------------------------------------------------------------\n")
    }
    
    scenario_end <- Sys.time()
    scenario_elapsed <- as.numeric(difftime(scenario_end, scenario_start, units = "hours"))
    
    tictoc::toc()
    
    cat("\n============================================================\n")
    cat("Finished scenario", s, "of", nrow(scenario_grid), "\n")
    cat("Scenario elapsed time:", round(scenario_elapsed, 2), "hours\n")
    cat("============================================================\n\n")
  }
  
  batch_files_existing <- all_batch_files[file.exists(all_batch_files)]
  
  cat("\n============================================================\n")
  cat("Combining", length(batch_files_existing), "batch files\n")
  cat("Started combining at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("============================================================\n")
  
  combine_start <- Sys.time()
  tictoc::tic("Combining batch files")
  
  combined_results <- purrr::map_dfr(
    batch_files_existing,
    function(f) {
      obj <- readRDS(f)
      obj$results
    }
  )
  
  tictoc::toc()
  
  combine_elapsed <- as.numeric(difftime(Sys.time(), combine_start, units = "mins"))
  
  saveRDS(
    list(
      config = config,
      scenario_grid = scenario_grid,
      batch_dir = batch_dir,
      batch_files = batch_files_existing,
      combine_elapsed_minutes = combine_elapsed,
      total_elapsed_hours = as.numeric(difftime(Sys.time(), overall_start, units = "hours")),
      results = combined_results
    ),
    config$out_file
  )
  
  tictoc::toc()
  
  overall_elapsed <- as.numeric(difftime(Sys.time(), overall_start, units = "hours"))
  
  cat("\n============================================================\n")
  cat("Finished all parallel batches\n")
  cat("Total elapsed time:", round(overall_elapsed, 2), "hours\n")
  cat("Combined result saved to:", config$out_file, "\n")
  cat("============================================================\n")
  
  combined_results
}
combine_parallel_batches <- function(batch_dir) {
  
  batch_files <- list.files(
    batch_dir,
    pattern = "^batch_results__scenario_.*\\.rds$",
    full.names = TRUE
  )
  
  if (length(batch_files) == 0) {
    stop("No batch result files found in: ", batch_dir)
  }
  
  combined_results <- purrr::map_dfr(
    batch_files,
    function(f) {
      obj <- readRDS(f)
      obj$results
    }
  )
  
  combined_results
}

build_scenario_grid <- function(config) {
  
  em_df <- purrr::imap_dfr(config$effect_modification, function(v, nm) {
    tibble::tibble(
      effect_mod_scenario = nm,
      eta1 = unname(v["eta1"]),
      eta2 = unname(v["eta2"])
    )
  })
  
  sample_size_df <- tidyr::crossing(
    N = config$N_grid,
    p_A_design = config$p_A_grid
  ) %>%
    dplyr::mutate(
      n_A = round(N * p_A_design)
    )
  
  tidyr::crossing(
    sample_size_df,
    tibble::tibble(covariate_scenario = config$covariate_scenarios),
    em_df,
    config$effect_drift_scenarios
  ) %>%
    dplyr::mutate(
      scenario_id = dplyr::row_number()
    )
}

run_simulation <- function(config, scenario_grid = NULL) {
  set.seed(config$seed)
  if (is.null(scenario_grid)) scenario_grid <- build_scenario_grid(config)
  all_results <- vector("list", nrow(scenario_grid))
  
  for (s in seq_len(nrow(scenario_grid))) {
    cat("Scenario", s, "of", nrow(scenario_grid), "\n")
    scenario_row <- scenario_grid[s, ]
    rep_results <- vector("list", config$n_rep)
    
    for (r in seq_len(config$n_rep)) {
      print(r)
      rep_results[[r]] <- tryCatch(run_one_replicate(config, scenario_row, rep_id = r),
                                   error = function(e) {
                                     warning(sprintf("Scenario %s replicate %s failed: %s", s, r, e$message))
                                     NULL
                                   })
      
      if (!is.null(config$save_every) && r %% config$save_every == 0) {
        cat("  replicate", r, "\n")
        partial_res <- bind_rows(rep_results)
        saveRDS(
          list(
            config = config,
            scenario_grid = scenario_grid,
            current_scenario = s,
            current_replicate = r,
            partial_results = partial_res,
            all_results = bind_rows(all_results)
          ),
          config$out_file
        )
      }
    }
    
    all_results[[s]] <- bind_rows(rep_results)
    if (!is.null(config$out_file)) {
      saveRDS(list(config = config, scenario_grid = scenario_grid, results = bind_rows(all_results)), config$out_file)
    }
  }
  bind_rows(all_results)
}

############################################################
## 7. Performance metrics and Method 1 assurance
############################################################

add_method1_indicators <- function(results, q_grid = c(0.5, 0.7)) {
  bind_rows(lapply(q_grid, function(q) {
    results %>%
      mutate(
        q = q,
        pass_ratio = ratio_A_All > q,
        true_pass_sample = r_true_sample > q,
        true_pass_model = r_true_model > q,
        false_assurance_sample = pass_ratio & !true_pass_sample,
        false_assurance_model = pass_ratio & !true_pass_model
      )
  }))
}

summarize_performance <- function(results, q_grid = c(0.5, 0.7)) {
  res_q <- add_method1_indicators(results, q_grid)
  
  scenario_cols <- c(
    "scenario_id",
    "N",
    "p_A_design",
    "n_A",
    "covariate_scenario",
    "effect_mod_scenario",
    "shift_type",
    "scenario",
    "trt_diff",
    "incompat_structure",
    "tau_A",
    "tau_RoW_target",
    "rho_row_A_like",
    "b0",
    "eta1",
    "eta2",
    "q",
    "method"
  )
  
  res_q %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(scenario_cols))) %>%
    dplyr::summarise(
      n_rep = dplyr::n(),
      n_global_success = sum(global_success, na.rm = TRUE),
      
      p_regionA = mean(p_regionA, na.rm = TRUE),
      D_A_sample = mean(D_A_sample, na.rm = TRUE),
      D_RoW_sample = mean(D_RoW_sample, na.rm = TRUE),
      D_All_sample = mean(D_All_sample, na.rm = TRUE),
      r_true_sample = mean(r_true_sample, na.rm = TRUE),
      D_A_model = mean(D_A_model, na.rm = TRUE),
      D_RoW_model = mean(D_RoW_model, na.rm = TRUE),
      D_All_model = mean(D_All_model, na.rm = TRUE),
      r_true_model = mean(r_true_model, na.rm = TRUE),
      
      # tau_A_target = mean(tau_A_target, na.rm = TRUE),
      # tau_RoW_target_check = mean(tau_RoW_target, na.rm = TRUE),
      # rho_row_A_like_target_check = mean(rho_row_A_like_target, na.rm = TRUE),
      # b0_target_check = mean(b0_target, na.rm = TRUE),
      
      prop_compatible_RoW = mean(prop_compatible_RoW, na.rm = TRUE),
      tau_compatible_RoW_mean = mean(tau_compatible_RoW_mean, na.rm = TRUE),
      tau_shifted_RoW_mean = mean(tau_shifted_RoW_mean, na.rm = TRUE),
      
      b1_shifted_mean = mean(b1_shifted_mean, na.rm = TRUE),
      b1_shifted_sd = mean(b1_shifted_sd, na.rm = TRUE),
      b1_shifted_min = mean(b1_shifted_min, na.rm = TRUE),
      b1_shifted_max = mean(b1_shifted_max, na.rm = TRUE),
      
      
      global_power = mean(global_success, na.rm = TRUE),
      mean_global_est = mean(D_All_hat, na.rm = TRUE),
      mean_global_se = mean(se_All, na.rm = TRUE),
      
      assurance_uncond = mean(pass_ratio, na.rm = TRUE),
      assurance_cond = ifelse(sum(global_success, na.rm = TRUE) > 0,
                              mean(pass_ratio[global_success], na.rm = TRUE), NA_real_),
      false_assurance_uncond_sample = mean(false_assurance_sample, na.rm = TRUE),
      false_assurance_cond_sample = ifelse(sum(global_success, na.rm = TRUE) > 0,
                                           mean(false_assurance_sample[global_success], na.rm = TRUE), NA_real_),
      false_assurance_uncond_model = mean(false_assurance_model, na.rm = TRUE),
      false_assurance_cond_model = ifelse(sum(global_success, na.rm = TRUE) > 0,
                                          mean(false_assurance_model[global_success], na.rm = TRUE), NA_real_),
      mean_ratio = mean(ratio_A_All, na.rm = TRUE),
      q05_ratio = quantile(ratio_A_All, 0.05, na.rm = TRUE),
      q50_ratio = quantile(ratio_A_All, 0.50, na.rm = TRUE),
      q95_ratio = quantile(ratio_A_All, 0.95, na.rm = TRUE),
      
      ci_width_mean = mean(ci_width_A, na.rm = TRUE),
      ci_width_sd = sd(ci_width_A, na.rm = TRUE),
      ci_width_q05 = quantile(ci_width_A, 0.05, na.rm = TRUE),
      ci_width_q25 = quantile(ci_width_A, 0.25, na.rm = TRUE),
      ci_width_median = quantile(ci_width_A, 0.50, na.rm = TRUE),
      ci_width_q75 = quantile(ci_width_A, 0.75, na.rm = TRUE),
      ci_width_q95 = quantile(ci_width_A, 0.95, na.rm = TRUE),
      coverage_sample = mean(cover_sample, na.rm = TRUE),
      coverage_model = mean(cover_model, na.rm = TRUE),
      
      mean_D_A_hat = mean(D_A_hat, na.rm = TRUE),
      median_D_A_hat = median(D_A_hat, na.rm = TRUE),
      q05_D_A_hat = quantile(D_A_hat, 0.05, na.rm = TRUE),
      q95_D_A_hat = quantile(D_A_hat, 0.95, na.rm = TRUE),
      bias_sample = mean(bias_sample, na.rm = TRUE),
      bias_model = mean(bias_model, na.rm = TRUE),
      sd_est = sd(D_A_hat, na.rm = TRUE),
      mean_se = mean(se_A, na.rm = TRUE),
      mse_sample = mean(sqerr_sample, na.rm = TRUE),
      rmse_sample = sqrt(mse_sample),
      mse_model = mean(sqerr_model, na.rm = TRUE),
      rmse_model = sqrt(mse_model),
      region_reject_two_sided = mean(reject_region_two_sided, na.rm = TRUE),
      frt_reject = mean(frt_reject, na.rm = TRUE),
      
      interaction_mean = mean(interaction_hat, na.rm = TRUE),
      interaction_sd = sd(interaction_hat, na.rm = TRUE),
      interaction_q05 = quantile(interaction_hat, 0.05, na.rm = TRUE),
      interaction_q25 = quantile(interaction_hat, 0.25, na.rm = TRUE),
      interaction_median = quantile(interaction_hat, 0.50, na.rm = TRUE),
      interaction_q75 = quantile(interaction_hat, 0.75, na.rm = TRUE),
      interaction_q95 = quantile(interaction_hat, 0.95, na.rm = TRUE),
      interaction_p_lt_010 = mean(interaction_p_lt_010, na.rm = TRUE),
      interaction_p_median = median(interaction_p, na.rm = TRUE),
      
      # mean_n_sel = mean(n_sel, na.rm = TRUE),
      # mean_ess_sel = mean(ess_sel, na.rm = TRUE),
      # mean_selected_compat = mean(selected_compat, na.rm = TRUE),
      # mean_selected_incompat = mean(selected_incompat, na.rm = TRUE),
      # mean_gamma0 = mean(gamma0, na.rm = TRUE),
      # mean_gamma1 = mean(gamma1, na.rm = TRUE),
      
      ## Number selected, total and by arm
      mean_n_sel = mean(n_sel, na.rm = TRUE),
      mean_n_sel_t = mean(n_sel_t, na.rm = TRUE),
      mean_n_sel_c = mean(n_sel_c, na.rm = TRUE),
      
      ## ESS, total and by arm
      mean_ess_sel = mean(ess_sel, na.rm = TRUE),
      mean_ess_sel_t = mean(ess_sel_t, na.rm = TRUE),
      mean_ess_sel_c = mean(ess_sel_c, na.rm = TRUE),
      
      ## Latent incompatible selected subjects
      mean_selected_incompat = mean(selected_incompat, na.rm = TRUE),
      mean_selected_incompat_t = mean(selected_incompat_t, na.rm = TRUE),
      mean_selected_incompat_c = mean(selected_incompat_c, na.rm = TRUE),
      
      ## Really biased selected subjects after b0/b1 corner-case correction
      mean_selected_biased = mean(selected_biased, na.rm = TRUE),
      mean_selected_biased_t = mean(selected_biased_t, na.rm = TRUE),
      mean_selected_biased_c = mean(selected_biased_c, na.rm = TRUE),
      
      ## Compatible selected subjects by observed-arm bias definition
      mean_selected_compat = mean(selected_compat, na.rm = TRUE),
      mean_selected_compat_t = mean(selected_compat_t, na.rm = TRUE),
      mean_selected_compat_c = mean(selected_compat_c, na.rm = TRUE),
      
      mean_gamma0 = mean(gamma0, na.rm = TRUE),
      mean_gamma1 = mean(gamma1, na.rm = TRUE),
      
      mcse_uncond = sqrt(assurance_uncond * (1 - assurance_uncond) / n_rep),
      mcse_cond = ifelse(n_global_success > 0,
                         sqrt(assurance_cond * (1 - assurance_cond) / n_global_success), NA_real_),
      .groups = "drop"
    ) %>%
    dplyr::group_by(
      scenario_id,
      N,
      p_A_design,
      n_A,
      covariate_scenario,
      effect_mod_scenario,
      shift_type,
      scenario,
      trt_diff,
      incompat_structure,
      tau_A,
      tau_RoW_target,
      rho_row_A_like,
      b0,
      eta1,
      eta2,
      q
    ) %>%
    dplyr::mutate(
      mse_sample_NB = mse_sample[method == "NB"][1],
      rel_mse_sample = mse_sample / mse_sample_NB
    ) %>%
    dplyr::ungroup()
}

summarize_mechanism_attribution <- function(perf,
                                            baseline_em = "EM0",
                                            compare_em = "EM1") {
  keep_cols <- c("N", "n_A", "covariate_scenario", "scenario",
                 "tau_A", "tau_RoW_target", "rho_row_A_like", "b0", "q", "method")
  metrics <- c("global_power", "assurance_uncond", "assurance_cond",
               "false_assurance_uncond_sample", "false_assurance_cond_sample",
               "ci_width_mean", "coverage_sample", "interaction_mean", "interaction_p_lt_010",
               "mse_sample", "rel_mse_sample")
  
  wide <- perf %>%
    dplyr::filter(effect_mod_scenario %in% c(baseline_em, compare_em)) %>%
    dplyr::select(dplyr::all_of(c(keep_cols, "effect_mod_scenario", metrics))) %>%
    tidyr::pivot_wider(names_from = effect_mod_scenario,
                       values_from = dplyr::all_of(metrics),
                       names_sep = "__")
  
  for (m in metrics) {
    b <- paste0(m, "__", baseline_em)
    c <- paste0(m, "__", compare_em)
    d <- paste0("delta_", m, "_", compare_em, "_minus_", baseline_em)
    if (b %in% names(wide) && c %in% names(wide)) {
      wide[[d]] <- wide[[c]] - wide[[b]]
    }
  }
  wide
}

make_run_tag <- function(config) {
  cov_tag <- paste(config$covariate_scenarios, collapse = "-")
  em_tag <- paste(names(config$effect_modification), collapse = "-")
  
  scen_tag <- if ("scenario" %in% names(config$effect_drift_scenarios)) {
    paste(config$effect_drift_scenarios$scenario, collapse = "-")
  } else {
    "SCEN"
  }
  N_tag<-   paste(config$N, collapse = "-")
  nA_tag <- paste(config$n_A_grid, collapse = "-")
  
  b0_tag <- if ("b0" %in% names(config$effect_drift_scenarios)) {
    paste(unique(config$effect_drift_scenarios$b0), collapse = "-")
  } else {
    "b0NA"
  }
  
  unbiased_tag <- if ("rho_row_A_like" %in% names(config$effect_drift_scenarios)) {
    paste0(100 * unique(config$effect_drift_scenarios$rho_row_A_like), "pct")
  } else {
    "unbiasedNA"
  }
  
  paste0(
    "N_", N_tag,
    "__nA_", nA_tag,
    #  "__b0_", b0_tag,
    # "__unbiased_", unbiased_tag,
    "__cov_", cov_tag,
    "__em_", em_tag,
    "__scen_", scen_tag,
    "__score_", config$conformal_score
  )
}

############################################################
## 8. Batch simulation runner: run one selected folder
############################################################
check_config_summary <- function(config, scenario_grid = NULL) {
  
  if (is.null(scenario_grid)) {
    scenario_grid <- build_scenario_grid(config)
  }
  
  cat("\n================ CONFIG SUMMARY ================\n")
  
  cat("seed:", config$seed, "\n")
  cat("n_rep:", config$n_rep, "\n")
  cat("save_every:", config$save_every, "\n")
  cat("q_grid:", paste(config$q_grid, collapse = ", "), "\n")
  
  cat("\n--- Sample size design ---\n")
  cat("N_grid:", paste(config$N_grid, collapse = ", "), "\n")
  cat("p_A_grid:", paste(config$p_A_grid, collapse = ", "), "\n")
  
  cat("\n--- Shift design ---\n")
  cat("covariate_scenarios:", paste(config$covariate_scenarios, collapse = ", "), "\n")
  cat("effect_modification:", paste(names(config$effect_modification), collapse = ", "), "\n")
  
  em_df <- purrr::imap_dfr(config$effect_modification, function(v, nm) {
    tibble::tibble(
      effect_mod_scenario = nm,
      eta1 = unname(v["eta1"]),
      eta2 = unname(v["eta2"])
    )
  })
  print(em_df)
  
  cat("\n--- Effect drift scenarios ---\n")
  print(config$effect_drift_scenarios)
  
  cat("\n--- Estimation settings ---\n")
  cat("qhat_method:", config$qhat_method, "\n")
  cat("gamma_strategy:", config$gamma_strategy, "\n")
  cat("n_rep_gamma:", config$n_rep_gamma, "\n")
  cat("use_variance_ratio:", config$use_variance_ratio, "\n")
  cat("conformal_score:", config$conformal_score, "\n")
  cat("region_se_type:", config$region_se_type, "\n")
  
  cat("\n--- Scenario grid ---\n")
  print(scenario_grid)
  
  cat("\nNumber of scenario rows:", nrow(scenario_grid), "\n")
  cat("================================================\n\n")
  
  invisible(
    list(
      config = config,
      scenario_grid = scenario_grid
    )
  )
}

sanitize_path <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

make_effect_drift_row <- function(trt_diff, incompat_structure) {
  
  ##########################################################
  ## Treatment-effect difference
  ##########################################################
  
  if (trt_diff == "equal") {
    
    tau_A <- 0.350
    tau_RoW_target <- 0.350
    
  } else if (trt_diff == "A_5pct_higher") {
    
    tau_A <- 0.350 * 1.05
    tau_RoW_target <- 0.350
    
  } else if (trt_diff == "A_10pct_lower") {
    
    tau_A <- 0.350 * 0.90
    tau_RoW_target <- 0.350
    
  } else if (trt_diff == "A_20pct_lower") {
    
    tau_A <- 0.350 * 0.80
    tau_RoW_target <- 0.350
    
  } else {
    
    stop(
      paste(
        "Unknown trt_diff.",
        "Use: equal, A_5pct_higher, A_10pct_lower, or A_20pct_lower."
      )
    )
  }
  
  ##########################################################
  ## RoW incompatibility structure
  ##########################################################
  ##
  ## rho_row_A_like = compatible RoW proportion.
  ##
  ## no_bias:
  ##   100% compatible RoW, no outcome shift.
  ##
  ## both_arms_20pct:
  ##   20% biased RoW, 80% compatible.
  ##
  ## both_arms_50pct:
  ##   50% biased RoW, 50% compatible.
  ##
  ## both_arms_80pct:
  ##   80% biased RoW, 20% compatible.
  ##
  ## trt_only_50pct:
  ##   50% incompatible RoW, control-arm shift b0 = 0.
  ##########################################################
  
  if (incompat_structure == "no_bias") {
    
    rho_row_A_like <- 1.00
    b0 <- 0.00
    
  } else if (incompat_structure == "both_arms_20pct") {
    
    rho_row_A_like <- 0.80
    b0 <- 0.40
    
  } else if (incompat_structure == "both_arms_50pct") {
    
    rho_row_A_like <- 0.50
    b0 <- 0.40
    
  } else if (incompat_structure == "both_arms_80pct") {
    
    rho_row_A_like <- 0.20
    b0 <- 0.40
    
  } else if (incompat_structure == "trt_only_50pct") {
    
    rho_row_A_like <- 0.50
    b0 <- 0.00
    
  } else {
    
    stop(
      paste(
        "Unknown incompat_structure.",
        "Use: no_bias, both_arms_20pct, both_arms_50pct,",
        "both_arms_80pct, or trt_only_50pct."
      )
    )
  }
  
  scenario_name <- paste(
    trt_diff,
    incompat_structure,
    paste0("rho", round(100 * rho_row_A_like)),
    paste0("b0_", gsub("\\.", "", sprintf("%.2f", b0))),
    sep = "_"
  )
  
  tibble::tibble(
    scenario = scenario_name,
    tau_A = tau_A,
    tau_RoW_target = tau_RoW_target,
    rho_row_A_like = rho_row_A_like,
    b0 = b0,
    trt_diff = trt_diff,
    incompat_structure = incompat_structure
  )
}

make_design_folder <- function(base_dir, shift_type, trt_diff, incompat_structure) {
  folder_name <- paste0(
    "shift_", sanitize_path(shift_type),
    "__trtdiff_", sanitize_path(trt_diff),
    "__rowincompat_", sanitize_path(incompat_structure)
  )
  
  file.path(base_dir, folder_name)
}

run_one_design_folder <- function(
    shift_type,
    trt_diff,
    incompat_structure,
    base_dir = "/Users/chais/Desktop/assurance/simulation_plan_144",
    N_grid = c(250, 500, 750),
    p_A_grid = c(0.10, 0.20, 0.40),
    n_rep = 1000,
    n_boot = 1000,
    n_rep_gamma = 100,
    n_cores = 10,
    batch_size = 10,
    save_every = 50,
    seed = 20260507
) {
  
  ##########################################################
  ## Check validity
  ##########################################################
  
  if (!(shift_type %in% c("no_shift", "outcome_shift_only", "covariate_plus_outcome_shift"))) {
    stop("shift_type must be no_shift, outcome_shift_only, or covariate_plus_outcome_shift.")
  }
  
  if (!(trt_diff %in% c("equal", "A_5pct_higher", "A_10pct_lower", "A_20pct_lower"))) {
    stop("trt_diff must be equal, A_5pct_higher, A_10pct_lower, or A_20pct_lower.")
  }
  
  if (!(incompat_structure %in% c("no_bias", "both_arms_20pct", "both_arms_50pct", "both_arms_80pct", "trt_only_50pct"))) {
    stop("incompat_structure must be no_bias, both_arms_20pct, both_arms_50pct, both_arms_80pct, or trt_only_50pct.")
  }
  
  if (trt_diff == "equal" && incompat_structure == "trt_only_50pct") {
    stop(
      paste(
        "Invalid setting:",
        "equal treatment effects cannot be combined with treatment-arm-only bias.",
        "Treatment-arm-only bias changes the treatment contrast by construction."
      )
    )
  }
  
  if (shift_type == "no_shift" && trt_diff != "equal") {
    stop("For no_shift reference case, use trt_diff = 'equal'.")
  }
  
  if (shift_type == "no_shift" && incompat_structure != "no_bias") {
    stop("For no_shift reference case, use incompat_structure = 'no_bias'.")
  }
  
  if (shift_type != "no_shift" && incompat_structure == "no_bias") {
    stop("Use incompat_structure = 'no_bias' only for the no_shift reference case.")
  }
  
  ##########################################################
  ## Create output folder
  ##########################################################
  
  out_dir <- make_design_folder(
    base_dir = base_dir,
    shift_type = shift_type,
    trt_diff = trt_diff,
    incompat_structure = incompat_structure
  )
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ##########################################################
  ## Index for saved files
  ##########################################################
  
  output_index <- list()
  counter <- 1
  
  ##########################################################
  ## Run each N and p_A setting separately
  ##########################################################
  
  for (N_now in N_grid) {
    
    for (p_A_now in p_A_grid) {
      
      ######################################################
      ## Create config
      ######################################################
      
      config <- make_default_config()
      
      config$seed <- seed
      config$n_rep <- n_rep
      config$save_every <- save_every
      
      config$region_se_type <- "bootstrap"
      config$n_boot <- n_boot
      config$parallel_gamma <- FALSE
      config$n_cores_gamma <- 1
      
      config$N_grid <- N_now
      config$p_A_grid <- p_A_now
      
      config$q_grid <- c(0.5, 0.7)
      
      config$gamma_strategy <- "bootstrap_arm"
      config$n_rep_gamma <- n_rep_gamma
      
      config$run_frt <- FALSE
      config$qhat_method <- "pS_true"
      config$use_variance_ratio <- FALSE
      config$frt_reselect_csb <- FALSE
      
      config$conformal_score <- "residual"
      config$conformal_formula <- Y ~ X1 + X2
      config$outcome_formula <- Y ~ X1 + X2
      config$alpha_cqr <- 0.10
      
      ######################################################
      ## Set shift type
      ######################################################
      
      if (shift_type == "no_shift") {
        
        ####################################################
        ## Reference case:
        ##   no covariate shift
        ##   no outcome shift
        ##   equal treatment effects
        ####################################################
        
        config$covariate_scenarios <- c("E")
        config$effect_modification <- config$effect_modification[c("EM0")]
        
      } else if (shift_type == "outcome_shift_only") {
        
        ####################################################
        ## Outcome shift only:
        ##   no covariate shift: E
        ##   no treatment-effect modification: EM0
        ####################################################
        
        config$covariate_scenarios <- c("E")
        config$effect_modification <- config$effect_modification[c("EM0")]
        
      } else if (shift_type == "covariate_plus_outcome_shift") {
        
        ####################################################
        ## Covariate + outcome shift:
        ##   covariate shift: C1
        ##   equal effect: EM0
        ##   non-equal effect: EM5
        ####################################################
        
        config$covariate_scenarios <- c("C1")
        
        if (trt_diff == "equal") {
          config$effect_modification <- config$effect_modification[c("EM0")]
        } else {
          config$effect_modification <- config$effect_modification[c("EM5")]
        }
      }
      
      ######################################################
      ## Set treatment-effect difference and RoW bias structure
      ######################################################
      
      config$effect_drift_scenarios <- make_effect_drift_row(
        trt_diff = trt_diff,
        incompat_structure = incompat_structure
      ) %>%
        dplyr::mutate(
          shift_type = shift_type
        )
      
      ######################################################
      ## File names
      ######################################################
      
      n_A_now <- round(N_now * p_A_now)
      pA_tag <- paste0(round(100 * p_A_now), "pct")
      
      run_tag <- paste0(
        "shift_", sanitize_path(shift_type),
        "__trtdiff_", sanitize_path(trt_diff),
        "__rowincompat_", sanitize_path(incompat_structure),
        "__N_", N_now,
        "__pA_", pA_tag,
        "__nA_", n_A_now,
        "__nrep_", config$n_rep,
        "__gamma_", config$gamma_strategy,
        "__score_", config$conformal_score
      )
      
      message("============================================================")
      message("Running: ", run_tag)
      message("Output folder: ", out_dir)
      message("============================================================")
      
      config$out_file <- file.path(
        out_dir,
        paste0("partial__", run_tag, ".rds")
      )
      
      ######################################################
      ## Build scenario grid
      ######################################################
      
      scenario_grid <- build_scenario_grid(config)
      check_config_summary(config, scenario_grid)
      
      ######################################################
      ## Run simulation
      ######################################################
      
      batch_dir <- file.path(
        out_dir,
        paste0("batches__", run_tag)
      )
      
      res <- run_simulation_parallel_batches(
        config = config,
        scenario_grid = scenario_grid,
        n_cores = n_cores,
        batch_size = batch_size,
        batch_dir = batch_dir,
        resume = TRUE
      )
      
      ######################################################
      ## Summarize performance
      ######################################################
      
      perf <- summarize_performance(
        results = res,
        q_grid = config$q_grid
      )
      
      #attr <- summarize_mechanism_attribution(perf)
      attr <- NULL 
      ######################################################
      ## Save files
      ######################################################
      
      full_file <- file.path(
        out_dir,
        paste0("full_results__", run_tag, ".rds")
      )
      
      perf_file <- file.path(
        out_dir,
        paste0("performance__", run_tag, ".csv")
      )
      
      scen_file <- file.path(
        out_dir,
        paste0("scenario_grid__", run_tag, ".csv")
      )
      
      saveRDS(
        list(
          config = config,
          scenario_grid = scenario_grid,
          results = res,
          performance = perf,
          attribution = attr
        ),
        full_file
      )
      
      write.csv(
        perf,
        file = perf_file,
        row.names = FALSE
      )
      
      write.csv(
        scenario_grid,
        file = scen_file,
        row.names = FALSE
      )
      
      ######################################################
      ## Store index
      ######################################################
      
      output_index[[counter]] <- tibble::tibble(
        shift_type = shift_type,
        trt_diff = trt_diff,
        incompat_structure = incompat_structure,
        N = N_now,
        p_A = p_A_now,
        n_A = n_A_now,
        n_rep = config$n_rep,
        n_rep_gamma = config$n_rep_gamma,
        region_se_type = config$region_se_type,
        n_boot = config$n_boot,
        n_cores = n_cores,
        batch_size = batch_size,
        qhat_method = config$qhat_method,
        gamma_strategy = config$gamma_strategy,
        conformal_score = config$conformal_score,
        out_dir = out_dir,
        batch_dir = batch_dir,
        run_tag = run_tag,
        partial_file = config$out_file,
        full_file = full_file,
        perf_file = perf_file,
        scen_file = scen_file
      )
      
      counter <- counter + 1
    }
  }
  
  ##########################################################
  ## Save folder-level index
  ##########################################################
  
  output_index <- dplyr::bind_rows(output_index)
  
  index_file <- file.path(
    out_dir,
    paste0(
      "output_index__shift_", sanitize_path(shift_type),
      "__trtdiff_", sanitize_path(trt_diff),
      "__rowincompat_", sanitize_path(incompat_structure),
      ".csv"
    )
  )
  
  write.csv(
    output_index,
    file = index_file,
    row.names = FALSE
  )
  
  message("Finished selected folder.")
  message("Index saved to: ", index_file)
  
  invisible(output_index)
}

########################################################################

out <- run_one_design_folder(
  n_rep = 1000,
  n_boot = 1000,
  n_rep_gamma = 100,
  n_cores = 10,
  batch_size = 10,
  N_grid = c(750),
  p_A_grid = c(0.20),
  shift_type = "outcome_shift_only",
  trt_diff = "A_5pct_higher",
  incompat_structure = "both_arms_20pct",
  base_dir = "/Users/chais/Desktop/assurance/simulation_plan_144"
)

out <- run_one_design_folder(
  n_rep = 1000,
  n_boot = 1000,
  n_rep_gamma = 100,
  n_cores = 10,
  batch_size = 10,
  N_grid = c(250),
  p_A_grid = c(0.10),
  shift_type = "outcome_shift_only",
  trt_diff = "equal",
  incompat_structure = "both_arms_20pct",
  base_dir = "/Users/chais/Desktop/assurance/simulation_plan_144"
)


# out <- run_one_design_folder(
#   shift_type = "covariate_plus_outcome_shift",
#   trt_diff = "equal",
#   incompat_structure = "both_arms_20pct",
#   base_dir = "/cwork/cl703/assurance/simulation_plan_144",
#   N_grid = c(250),
#   p_A_grid = c(0.10),
#   n_rep = 1000
# )