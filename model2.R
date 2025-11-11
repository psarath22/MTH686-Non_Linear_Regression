d <- read.table("set-130.dat", header = FALSE)
t <- as.numeric(d[,1])
y <- as.numeric(d[,2])
n <- length(y)

# ----------------------
# Helpers
# ----------------------
# safe denominator: avoid values too close to zero
safe_den <- function(b0, b1, tvec, eps = 1e-8) {
  den <- b0 + b1 * tvec
  # if any denominator ~ 0, nudge to +/- eps preserving sign if possible
  near_zero <- abs(den) < eps
  if (any(near_zero)) {
    den[near_zero] <- sign(den[near_zero]) * eps
    # if sign is 0 (exactly 0), set to eps
    den[near_zero & den == 0] <- eps
  }
  return(den)
}

# model function
f_model <- function(theta, tvec) {
  # theta = c(a0, a1, b0, b1)
  a0 <- theta[1]; a1 <- theta[2]; b0 <- theta[3]; b1 <- theta[4]
  den <- safe_den(b0, b1, tvec)
  (a0 + a1 * tvec) / den
}

# full Jacobian (n x 4) of f wrt (a0, a1, b0, b1)
jacobian_full <- function(theta, tvec) {
  a0 <- theta[1]; a1 <- theta[2]; b0 <- theta[3]; b1 <- theta[4]
  den <- safe_den(b0, b1, tvec)
  num <- a0 + a1 * tvec
  d_da0 <- 1 / den
  d_da1 <- tvec / den
  d_db0 <- - num / (den^2)
  d_db1 <- - tvec * num / (den^2)
  cbind(d_da0, d_da1, d_db0, d_db1)
}

# LM-style damped GN update for all 4 params
gn_lm_update <- function(theta, tvec, yvec, lambda_init = 1e-4, max_iter_lambda = 12) {
  f <- f_model(theta, tvec)
  r <- yvec - f
  J <- jacobian_full(theta, tvec)  # n x 4
  JJ <- t(J) %*% J
  Jr <- t(J) %*% r
  lambda <- lambda_init
  I4 <- diag(ncol(JJ))
  rss_old <- sum(r^2)
  for (k in 1:max_iter_lambda) {
    A <- JJ + lambda * I4
    delta <- tryCatch({ solve(A, Jr) }, error = function(e) qr.solve(A, Jr))
    theta_try <- theta + as.numeric(delta)
    # ensure denominator not degenerate
    den_try <- theta_try[3] + theta_try[4] * tvec
    if (any(abs(den_try) < 1e-8)) {
      lambda <- lambda * 10
      next
    }
    f_try <- f_model(theta_try, tvec)
    rss_try <- sum((yvec - f_try)^2)
    if (is.finite(rss_try) && rss_try < rss_old) {
      return(list(theta = theta_try, rss = rss_try, delta = as.numeric(delta), lambda = lambda))
    }
    lambda <- lambda * 10
  }
  # fallback: tiny step based on raw JJ solve (if possible)
  delta_raw <- tryCatch({ solve(JJ, Jr) }, error = function(e) qr.solve(JJ, Jr))
  theta_new <- theta + 1e-4 * as.numeric(delta_raw)
  rss_new <- sum((yvec - f_model(theta_new, tvec))^2)
  return(list(theta = theta_new, rss = rss_new, delta = as.numeric(delta_raw)*1e-4, lambda = NA))
}

# ----------------------
# 1. Initial guesses (data-driven)
# ----------------------
# Use simple linear regression as baseline scale; more elaborate initialization may be added
lm0 <- lm(y ~ t)
a0_init <- coef(lm0)[1]
a1_init <- coef(lm0)[2]
b0_init <- 1.0
b1_init <- 0.0

# safe fallbacks
if (!is.finite(a0_init)) a0_init <- median(y)
if (!is.finite(a1_init)) a1_init <- 0

theta <- c(a0_init, a1_init, b0_init, b1_init)
names(theta) <- c("a0","a1","b0","b1")
cat("Initial theta:\n"); print(theta)

# ----------------------
# 2. Gauss-Newton / Levenberg-Marquardt iterations
# ----------------------
maxiter <- 2000
tol_param <- 1e-12
converged <- FALSE
rss_prev <- sum((y - f_model(theta, t))^2)

for (iter in 1:maxiter) {
  update <- gn_lm_update(theta, t, y, lambda_init = 1e-4, max_iter_lambda = 12)
  theta_new <- update$theta
  rss_new <- update$rss
  
  step_norm <- sqrt(sum((theta_new - theta)^2))
  rel_rss_impr <- (rss_prev - rss_new) / (1 + rss_prev)
  
  theta <- theta_new
  rss_prev <- rss_new
  
  if (step_norm < tol_param) { converged <- TRUE; break }
  if (abs(rel_rss_impr) < 1e-12) { converged <- TRUE; break }
}
cat("\nFinished after", iter, "iterations. Converged:", converged, "\n")
cat("Final theta (a0,a1,b0,b1):\n"); print(theta)

# ----------------------
# 3. Predictions, residuals
# ----------------------
yhat <- f_model(theta, t)
r <- y - yhat
p <- length(theta)
df <- n - p

# ----------------------
# 4. Variance estimate and covariance (robust via SVD pseudoinverse if needed)
# ----------------------
Jfinal <- jacobian_full(theta, t)
JJ_final <- t(Jfinal) %*% Jfinal

# SVD pseudoinverse helper
svd_pinv <- function(A, tol = NULL) {
  s <- svd(A)
  d <- s$d
  if (is.null(tol)) tol <- max(dim(A)) * max(d) * .Machine$double.eps
  d_inv <- ifelse(d > tol, 1/d, 0)
  pinv <- s$v %*% (diag(d_inv, nrow = length(d_inv)) %*% t(s$u))
  attr(pinv, "svd") <- s
  attr(pinv, "tol") <- tol
  return(pinv)
}

# diagnostics
sv <- svd(JJ_final)$d
cond_number <- ifelse(min(sv) > 0, max(sv)/min(sv), Inf)
rank_est <- sum(sv > max(dim(JJ_final)) * max(sv) * .Machine$double.eps)
cat(sprintf("JJ_final: estimated rank = %d / %d, cond = %.3e\n", rank_est, ncol(Jfinal), cond_number))

s2 <- sum(r^2) / df

use_pinv <- (rank_est < ncol(Jfinal)) || (cond_number > 1e12)

if (!use_pinv) {
  cov_theta <- tryCatch({
    s2 * solve(JJ_final)
  }, error = function(e) {
    s2 * svd_pinv(JJ_final)
  })
} else {
  cov_theta <- s2 * svd_pinv(JJ_final)
  warning("JJ_final singular or ill-conditioned — used SVD pseudoinverse for covariance.")
}

# guard against tiny negative diagonal due to numerics
se_theta <- sqrt(pmax(0, diag(cov_theta)))

# ----------------------
# 5. 95% CIs (t-based)
# ----------------------
tval <- qt(0.975, df)
ci_low <- theta - tval * se_theta
ci_high <- theta + tval * se_theta

# delta-method for sigma2 and sigma
se_s2 <- sqrt(2 * s2^2 / df)
se_s <- sqrt(s2 / (2 * df))
ci_s2_low <- s2 - tval * se_s2
ci_s2_high <- s2 + tval * se_s2
ci_s_low <- sqrt(s2) - tval * se_s
ci_s_high <- sqrt(s2) + tval * se_s

# ----------------------
# 5. Combined table (params, sigma2, sigma)
# ----------------------
param_names <- c("a0","a1","b0","b1")
tab_params <- data.frame(
  Estimate = round(as.numeric(theta), 6),
  StdError = round(se_theta, 6),
  CI_lower = round(ci_low, 6),
  CI_upper = round(ci_high, 6),
  row.names = param_names
)

tab_sigma <- data.frame(
  Estimate = round(c(s2, sqrt(s2)), 6),
  StdError = round(c(se_s2, se_s), 6),
  CI_lower = round(c(ci_s2_low, ci_s_low), 6),
  CI_upper = round(c(ci_s2_high, ci_s_high), 6),
  row.names = c("sigma2","sigma")
)

combined <- rbind(tab_params, tab_sigma)
cat("\nCombined table: Estimates and 95% CIs (t-based)\n")
print(combined)

# Save table
write.csv(combined, "Model2_rational_table.csv", row.names = TRUE)

# ----------------------
# 6. Mean sum of residual squares (MSRS)
# ----------------------
MSRS <- mean(r^2)
cat("MSRS:", round(MSRS, 6), "\n")

# ----------------------
# 7. Plots (display & save)
# ----------------------
# Residuals vs t
plot(t, r, pch = 20, xlab = "t", ylab = "Residuals", main = "Residuals vs t")
abline(h = 0, lty = 2, col = "blue")
png("Model2_Residuals.png", width = 1200, height = 800, res = 150)
plot(t, r, pch = 20, xlab = "t", ylab = "Residuals", main = "Residuals vs t")
abline(h = 0, lty = 2, col = "blue")
dev.off()

# Q-Q
qqnorm(r, main = "Q-Q Plot of Residuals")
qqline(r, col = "red")
abline(0, 1, col = "blue", lty = 2, lwd = 2)
png("Model2_qq.png", width = 1200, height = 800, res = 150)
qqnorm(r, main = "Q-Q Plot of Residuals")
qqline(r, col = "red")
abline(0, 1, col = "blue", lty = 2, lwd = 2)
dev.off()

# Observed vs fitted
plot(t, y, pch = 20, xlab = "t", ylab = "y", main = "Observed Data and Fitted Curve")
tg <- seq(min(t), max(t), length.out = 400)
yg <- (theta[1] + theta[2] * tg) / safe_den(theta[3], theta[4], tg)
lines(tg, yg, lwd = 2, col = "red")
points(t, y, pch = 20)
png("Model2_ob_ft.png", width = 1200, height = 800, res = 150)
plot(t, y, pch = 20, xlab = "t", ylab = "y", main = "Observed Data and Fitted Curve")
lines(tg, yg, lwd = 2, col = "red")
points(t, y, pch = 20)
dev.off()
