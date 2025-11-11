d <- read.table("set-130.dat", header = FALSE)
t <- as.numeric(d[,1])
y <- as.numeric(d[,2])
n <- length(y)

# ---- 1. Design matrix and OLS (explicit formula) ----
X <- cbind(1, t, t^2, t^3, t^4)    # n x p
p <- ncol(X)
XtX <- t(X) %*% X
b <- solve(XtX, t(X) %*% y)        

# Predictions and residuals
yhat <- as.numeric(X %*% b)
r <- y - yhat


#2. Variance estimates and cov of b
df <- n - p
s2 <- sum(r^2) / df              
covb <- s2 * solve(XtX)         
se_b <- sqrt(diag(covb))        


#3. 95% CIs using normal approx (z = 1.96)
z <- 1.96
ci_b_low  <- as.numeric(b) - z * se_b
ci_b_high <- as.numeric(b) + z * se_b

# Delta-method SEs for sigma^2 and sigma
se_s2 <- sqrt(2 * s2^2 / df)      # approx std error for s^2
se_s  <- sqrt(s2 / (2 * df))      # approx std error for s

ci_s2_low  <- s2 - z * se_s2
ci_s2_high <- s2 + z * se_s2
ci_s_low   <- sqrt(s2) - z * se_s
ci_s_high  <- sqrt(s2) + z * se_s

# ---- 4. Combined table (betas, sigma2, sigma) ----
beta_names <- c("beta0","beta1","beta2","beta3","beta4")
tab_b <- data.frame(
  Estimate = round(as.numeric(b), 6),
  StdError = round(se_b, 6),
  CI_lower = round(ci_b_low, 6),
  CI_upper = round(ci_b_high, 6),
  row.names = beta_names
)

tab_sigma <- data.frame(
  Estimate = round(c(s2, sqrt(s2)), 6),
  StdError = round(c(se_s2, se_s), 6),
  CI_lower = round(c(ci_s2_low, ci_s_low), 6),
  CI_upper = round(c(ci_s2_high, ci_s_high), 6),
  row.names = c("sigma2", "sigma")
)

combined <- rbind(tab_b, tab_sigma)

# Print combined table
cat("\nCombined table: Estimates and 95% CIs (normal approx ±1.96*SE)\n")
print(combined)

# 5. Save combined table
write.csv(combined, "Model3_table.csv", row.names = TRUE)

# 6. Mean sum of residual squares
MSRS <- mean(r^2) 
cat("Mean Sum of Residual Squares (MSRS):", round(MSRS, 6), "\n")


# 7. Plots
# Residuals vs t
plot(t, r, pch = 20, xlab = "t", ylab = "Residuals",main = "Residuals vs t")
abline(h = 0, lty = 2,col = "blue")
png("Model3_Residuals.png", width = 1200, height = 800, res = 150)
plot(t, r, pch = 20, xlab = "t", ylab = "Residuals",
     main = "Residuals vs t")
abline(h = 0, lty = 2, col = "blue")
dev.off()


# Q–Q plot of residuals
qqnorm(r, main = "Q–Q Plot of Residuals")
qqline(r,col = "red")
abline(0, 1, col = "blue", lty = 2, lwd = 2)
png("Model3_qq.png", width = 1200, height = 800, res = 150)
qqnorm(r, main = "Q–Q Plot of Residuals")
abline(0, 1, col = "blue", lty = 2, lwd = 2)
qqline(r,col = "red")
dev.off()


# Observed data and fitted curve
plot(t, y, pch = 20, xlab = "t", ylab = "y",main = "Observed Data and Fitted Curve")
tg <- seq(min(t), max(t), length.out = 400)
Xg <- cbind(1, tg, tg^2, tg^3, tg^4)
lines(tg, as.numeric(Xg %*% b), lwd = 2,col = "red")
points(t, y, pch = 20)

png("Model3_ob_ft.png", width = 1200, height = 800, res = 150)
plot(t, y, pch = 20, xlab = "t", ylab = "y",main = "Observed Data and Fitted Curve")
tg <- seq(min(t), max(t), length.out = 400)
Xg <- cbind(1, tg, tg^2, tg^3, tg^4)
lines(tg, as.numeric(Xg %*% b), lwd = 2,col = "red")
points(t, y, pch = 20)
dev.off()