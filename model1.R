# Model1_alternating_GN.R
d <- read.table("set-130.dat", header = FALSE)
t <- as.numeric(d[,1])
y <- as.numeric(d[,2])
n <- length(y)

# ---- helper functions (fixed and vectorized) ----

# Beta is full vector: c(alpha0, alpha1, alpha2, beta1, beta2)
best_alpha_1 <- function(Beta) {
  # build design matrix for alpha given Beta (columns: 1, exp(b1 t), exp(b2 t))
  p <- length(t)
  X <- matrix(0, nrow = p, ncol = 3)
  X[,1] <- 1
  X[,2] <- exp(Beta[4] * t)
  X[,3] <- exp(Beta[5] * t)
  # solve for alpha: (X'X) alpha = X'y
  XtX <- t(X) %*% X
  Xty <- t(X) %*% y
  alpha.new <- tryCatch({
    as.vector(solve(XtX, Xty))
  }, error = function(e) {
    as.vector(qr.solve(XtX, Xty))
  })
  # return updated full Beta: alphas replaced, betas unchanged
  return(c(alpha.new, Beta[4:5]))
}

best_beta_1_newton <- function(Beta) {
  # Given Beta = (a0,a1,a2,b1,b2) with alphas fixed,
  # compute a Gauss-Newton update for b1,b2 and return full updated Beta
  a0 <- Beta[1]; a1 <- Beta[2]; a2 <- Beta[3]; b1 <- Beta[4]; b2 <- Beta[5]
  # model and residual
  f <- a0 + a1 * exp(b1 * t) + a2 * exp(b2 * t)
  r <- y - f            # n-vector
  # Jacobian of f wrt betas (n x 2): df/db1 = a1 * t * exp(b1 t), df/db2 = a2 * t * exp(b2 t)
  Jb <- cbind(a1 * t * exp(b1 * t), a2 * t * exp(b2 * t))  # n x 2
  # normal eq: (J'J) delta = J' (y - f) = J' r
  lambda <- 1e-3   # small regularization term
  JJ <- t(Jb) %*% Jb + lambda * diag(2)  # add λI
  Jr <- t(Jb) %*% r
  delta <- tryCatch({
    solve(JJ, Jr)
  }, error = function(e) {
    qr.solve(JJ, Jr)
  })
  
  b_new <- c(b1, b2) + as.numeric(delta)
  return(c(a0, a1, a2, b_new[1], b_new[2]))
}

# full Jacobian w.r.t all parameters for covariance at the end
full_jacobian <- function(Beta) {
  a1 <- Beta[2]; a2 <- Beta[3]; b1 <- Beta[4]; b2 <- Beta[5]
  E1 <- exp(b1 * t); E2 <- exp(b2 * t)
  # columns: d f / d a0, d f / d a1, d f / d a2, d f / d b1, d f / d b2
  cbind(
    rep(1, length(t)),          # df/da0
    E1,                         # df/da1
    E2,                         # df/da2
    a1 * t * E1,                # df/db1
    a2 * t * E2                 # df/db2
  )
}

# ---- initial guesses (same heuristics you used earlier) ----
alpha0_init <- 2
alpha1_init <- 4
alpha2_init <- -0.5
beta1_init  <- -0.4
beta2_init  <- 0.05
Beta <- c(alpha0_init, alpha1_init, alpha2_init, beta1_init, beta2_init)
names(Beta) <- c("alpha0","alpha1","alpha2","beta1","beta2")
cat("Initial Beta:\n"); print(Beta)

# ---- alternating algorithm ----
maxiter <- 200
tol <- 1e-10
iter <- 0
converged <- FALSE
rss_prev <- Inf

while (iter < maxiter) {
  iter <- iter + 1
  # 1) update alphas conditionally by least squares
  Beta_alpha_upd <- best_alpha_1(Beta)
  # 2) update betas by GN (Newton-like) step, keeping alphas fixed
  Beta_beta_upd  <- best_beta_1_newton(Beta_alpha_upd)
  
  # optional damping/backtracking if RSS increases
  f_new <- Beta_beta_upd[1] + Beta_beta_upd[2] * exp(Beta_beta_upd[4] * t) +
    Beta_beta_upd[3] * exp(Beta_beta_upd[5] * t)
  rss_new <- sum((y - f_new)^2)
  
  if (rss_new > rss_prev) {
    # backtrack on GN step for betas: try halving the GN step up to 10 times
    # compute the GN delta explicitly and apply damping to the beta components
    # compute delta_b = Beta_beta_upd[4:5] - Beta_alpha_upd[4:5]
    delta_b <- Beta_beta_upd[4:5] - Beta_alpha_upd[4:5]
    damp <- 0.5
    improved <- FALSE
    for (k in 1:10) {
      Beta_try <- Beta_alpha_upd
      Beta_try[4:5] <- Beta_alpha_upd[4:5] + damp * delta_b
      f_try <- Beta_try[1] + Beta_try[2] * exp(Beta_try[4] * t) +
        Beta_try[3] * exp(Beta_try[5] * t)
      rss_try <- sum((y - f_try)^2)
      if (rss_try < rss_prev) {
        Beta <- Beta_try
        rss_prev <- rss_try
        improved <- TRUE
        break
      }
      damp <- damp * 0.5
    }
    if (!improved) {
      # if cannot improve, accept small step and continue
      Beta <- Beta_alpha_upd
      Beta[4:5] <- Beta_alpha_upd[4:5] + 1e-4 * delta_b
      rss_prev <- sum((y - (Beta[1] + Beta[2]*exp(Beta[4]*t) + Beta[3]*exp(Beta[5]*t)))^2)
    }
  } else {
    Beta <- Beta_beta_upd
    rss_prev <- rss_new
  }
  
  # check convergence by parameter step size and RSS relative change
  # compute parameter step norm relative to parameter magnitudes
  # (use small epsilon to avoid division by zero)
  step_norm <- sqrt(sum((c(Beta) - c(Beta_beta_upd))^2))
  if (step_norm < tol) {
    converged <- TRUE
    break
  }
  # also stop if change in RSS is tiny
  if (iter > 1) {
    # if relative improvement tiny, stop
    # compute current RSS
    f_curr <- Beta[1] + Beta[2]*exp(Beta[4]*t) + Beta[3]*exp(Beta[5]*t)
    rss_curr <- sum((y - f_curr)^2)
    if (abs(rss_prev - rss_curr) / (1 + rss_prev) < 1e-12) {
      converged <- TRUE
      break
    }
  }
}

cat("\nFinished after", iter, "iterations. Converged:", converged, "\n")
cat("Final Beta:\n"); print(Beta)

# ---- Predictions, residuals ----
yhat <- Beta[1] + Beta[2]*exp(Beta[4]*t) + Beta[3]*exp(Beta[5]*t)
r <- y - yhat
p <- length(Beta)
df <- n - p

# ---- Variance estimate and covariance of Beta (approx from full Jacobian) ----
s2 <- sum(r^2) / df
Jfull <- full_jacobian(Beta)    # n x p
JJ_full <- t(Jfull) %*% Jfull
cov_beta <- tryCatch({
  s2 * solve(JJ_full)
}, error = function(e) {
  s2 * qr.solve(JJ_full)
})
se_beta <- sqrt(diag(cov_beta))

# ---- 95% CIs using normal approx (z = 1.96) ----
z <- 1.96
ci_low  <- Beta - z * se_beta
ci_high <- Beta + z * se_beta

# Delta-method SEs for sigma^2 and sigma
se_s2 <- sqrt(2 * s2^2 / df)
se_s  <- sqrt(s2 / (2 * df))
ci_s2_low  <- s2 - z * se_s2
ci_s2_high <- s2 + z * se_s2
ci_s_low   <- sqrt(s2) - z * se_s
ci_s_high  <- sqrt(s2) + z * se_s

# ---- Combined table (betas, sigma2, sigma) ----
param_names <- c("alpha0","alpha1","alpha2","beta1","beta2")
tab_params <- data.frame(
  Estimate = round(as.numeric(Beta), 6),
  StdError = round(se_beta, 6),
  CI_lower = round(ci_low, 6),
  CI_upper = round(ci_high, 6),
  row.names = param_names
)

tab_sigma <- data.frame(
  Estimate = round(c(s2, sqrt(s2)), 6),
  StdError = round(c(se_s2, se_s), 6),
  CI_lower = round(c(ci_s2_low, ci_s_low), 6),
  CI_upper = round(c(ci_s2_high, ci_s_high), 6),
  row.names = c("sigma2", "sigma")
)

combined <- rbind(tab_params, tab_sigma)

cat("\nCombined table: Estimates and 95% CIs (normal approx ±1.96*SE)\n")
print(combined)

# 5. Save combined table
write.csv(combined, "Model1_table.csv", row.names = TRUE)

# 6. Mean sum of residual squares
MSRS <- mean(r^2) 
cat("Mean Sum of Residual Squares (MSRS):", round(MSRS, 6), "\n")


# 7. Plots
# Residuals vs t
plot(t, r, pch = 20, xlab = "t", ylab = "Residuals", main = "Residuals vs t")
abline(h = 0, lty = 2, col = "blue")
png("Model1_Residuals.png", width = 1200, height = 800, res = 150)
plot(t, r, pch = 20, xlab = "t", ylab = "Residuals", main = "Residuals vs t")
abline(h = 0, lty = 2, col = "blue")
dev.off()

# Q-Q
qqnorm(r, main = "Q–Q Plot of Residuals")
qqline(r, col = "red")
abline(0, 1, col = "blue", lty = 2, lwd = 2)

png("Model1_qq.png", width = 1200, height = 800, res = 150)
qqnorm(r, main = "Q–Q Plot of Residuals")
qqline(r, col = "red")
abline(0, 1, col = "blue", lty = 2, lwd = 2)
dev.off()

# Observed vs fitted
plot(t, y, pch = 20, xlab = "t", ylab = "y", main = "Observed Data and Fitted Curve")
tg <- seq(min(t), max(t), length.out = 400)
yg <- Beta[1] + Beta[2]*exp(Beta[4]*tg) + Beta[3]*exp(Beta[5]*tg)
lines(tg, yg, lwd = 2, col = "red")
points(t, y, pch = 20)
png("Model1_ob_ft.png", width = 1200, height = 800, res = 150)
plot(t, y, pch = 20, xlab = "t", ylab = "y", main = "Observed Data and Fitted Curve")
lines(tg, yg, lwd = 2, col = "red")
points(t, y, pch = 20)
dev.off()

cat("\nSaved: Model1_table_alternating.csv, Model1_Residuals_alt.png, Model1_qq_alt.png, Model1_ob_ft_alt.png\n")
