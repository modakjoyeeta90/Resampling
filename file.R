# ================================================================
# PROBLEM 1
# Population: X ~ N(2,1), so mu = E(X) = 2
# Plug-in estimator: T_n = g(X_bar) = exp(X_bar^2)
# True value: g(mu) = exp(mu^2) = exp(4)
# ================================================================
set.seed(42)
g <- function(x) exp(mean(x)^2)
B_p1 <- 999

jackknife_bias <- function(x) {
  n         <- length(x)
  Tn        <- g(x)
  xbar_loo  <- (n*mean(x) - x) / (n-1)
  T_loo     <- exp(xbar_loo^2)
  (n-1) * (mean(T_loo) - Tn)
}

# (i) Performance of JK bias estimator at n=30 and n=200
# Performance = Avg JK bias, Simulated true bias, RMSE
study <- function(n, R=1000){
  true.theta <- exp(4)          # g(mu) = exp(mu^2) at mu=2
  bias.est   <- numeric(R)
  true.bias  <- numeric(R)
  for(r in 1:R){
    x            <- rnorm(n, mean=2, sd=1)
    Tn           <- g(x)
    bias.est[r]  <- jackknife_bias(x)        # JK bias estimate
    true.bias[r] <- Tn - true.theta          # true bias for this sample
  }
  cat(sprintf("\nn = %d\n", n))
  cat(sprintf("  Avg JK Bias Estimate : %.5f\n", mean(bias.est)))
  cat(sprintf("  Simulated True Bias  : %.5f\n", mean(true.bias)))
  cat(sprintf("  RMSE of JK Bias      : %.5f\n",
              sqrt(mean((bias.est - true.bias)^2))))
}

study(30)
study(200)

# (ii) Simulated bias of T_JACK for n=50
n <- 50
Tcorr_vals <- replicate(B_p1, {
  x  <- rnorm(n, 2, 1)
  Tn <- g(x)
  bj <- jackknife_bias(x)
  Tn - bj
})
simulated_bias_Tjack <- mean(Tcorr_vals) - exp(4)
cat(sprintf("\nSimulated bias of T_JACK (n=50): %.6f\n", simulated_bias_Tjack))
cat(sprintf("True value = exp(4) = %.4f\n", exp(4)))

# (iii) Delta vs JK variance
jackknife_var <- function(x) {
  n        <- length(x)
  xbar_loo <- (n*mean(x) - x) / (n-1)
  T_loo    <- exp(xbar_loo^2)
  ((n-1)/n) * sum((T_loo - mean(T_loo))^2)
}

ns      <- c(10, 30, 50, 100, 200)
delta_v <- 16*exp(8)/ns
MC_reps <- 200
jk_v    <- sapply(ns, function(n)
  mean(replicate(MC_reps, jackknife_var(rnorm(n,2,1)))))

cat("\nn     | Delta var     | JK var (MC avg)\n")
for(k in seq_along(ns))
  cat(sprintf("n=%-4d| %.6f    | %.6f\n", ns[k], delta_v[k], jk_v[k]))
par(mfrow=c(1,1))
plot(ns, delta_v, type="b", col="blue", pch=16,
     xlab="n", ylab="Variance of T_n",
     main="Delta method vs Jackknife variance of exp(X_bar^2)\n(JK averaged over 200 MC reps)",
     ylim=range(c(delta_v, jk_v)))
lines(ns, jk_v, type="b", col="red", pch=17)
legend("topright",
       legend=c("Delta: (4e^4)^2/n", "Jackknife (MC avg)"),
       col=c("blue","red"), pch=c(16,17), lty=1)



library(boot)
# ============================================================
# FULL CODE: Q2 and Q3 (CORRECTED, CONSISTENT)
# ============================================================
set.seed(123)
lambda <- 2          # true mean of T (given, known population value)
B      <- 1000
alpha  <- 0.05
true_median <- lambda * log(2)
cat("True median of Exp(mean=2):", round(true_median, 4), "\n\n")

# ============================================================
# Simulation: behavior of S_hat(theta_hat_1/2) across many samples
# T ~ Exp(mean = lambda = 2), n = 30
# ============================================================

set.seed(123)
lambda <- 2
n      <- 30
R      <- 1000              # number of simulation repetitions

true_median <- lambda * log(2)
true_S      <- exp(-true_median / lambda)   # = 0.5

S_hat_vals     <- numeric(R)
theta_hat_vals <- numeric(R)

for (r in 1:R) {
  x <- rexp(n, rate = 1/lambda)
  theta_hat_vals[r] <- median(x)
  S_hat_vals[r]      <- exp(-theta_hat_vals[r] / lambda)
}

cat("True S(true median)   :", round(true_S, 4), "\n")
cat("Mean of S_hat          :", round(mean(S_hat_vals), 4), "\n")

# ============================================================
# Q2(i): VARIANCE OF S_hat(theta_hat_1/2) at n=20 and n=100
# ============================================================
cat("============================================================\n")
cat("Q2(i): VARIANCE OF S_hat(theta_hat_1/2)\n")
cat("============================================================\n\n")

variance_comparison <- function(n) {
  x         <- rexp(n, rate = 1/lambda)
  theta_hat <- median(x)
  S_est     <- exp(-theta_hat / lambda)
  
  # --- DELTA METHOD ---
  # Var(theta_hat) via asymptotic median formula, using TRUE lambda
  # f(true median) = (1/lambda) * exp(-log2) = 1/(2*lambda)
  # Var(median) = 1/(4n f^2) = lambda^2/n
  var_median <- (lambda^2) / n
  dS_dtheta  <- (-1 / lambda) * exp(-theta_hat / lambda)
  var_delta  <- (dS_dtheta^2) * var_median
  
  # --- BOOTSTRAP variance of S_hat ---
  boot_S <- replicate(B, {
    x_b <- sample(x, n, replace = TRUE)
    exp(-median(x_b) / lambda)
  })
  var_boot <- var(boot_S)
  
  cat("n =", n, "\n")
  cat("  theta_hat (sample median) :", round(theta_hat, 4), "\n")
  cat("  S_hat(theta_hat)          :", round(S_est, 4), "\n")
  cat("  Variance (Delta Method)   :", round(var_delta, 6), "\n")
  cat("  Variance (Bootstrap)      :", round(var_boot, 6), "\n\n")
}

variance_comparison(20)
variance_comparison(30)
variance_comparison(100)

# ============================================================
# Q2(ii): CONFIDENCE INTERVALS OF theta_hat_1/2 (the median itself) at n=30
# ============================================================
cat("============================================================\n")
cat("Q2(ii): CONFIDENCE INTERVALS OF theta_hat_1/2 (n=30)\n")
cat("============================================================\n\n")

n         <- 30
x         <- rexp(n, rate = 1/lambda)
theta_hat <- median(x)

cat("Sample median (theta_hat) :", round(theta_hat, 4), "\n")
cat("True median               :", round(true_median, 4), "\n\n")

# Bootstrap distribution of theta_hat
boot_medians <- replicate(B, {
  x_b <- sample(x, n, replace = TRUE)
  median(x_b)
})
se_boot <- sd(boot_medians)

# --- (a) DELTA METHOD CI for theta_hat ---
# Var(theta_hat) = lambda^2 / n  (asymptotic variance of median for Exp(mean=lambda))
se_delta <- sqrt((lambda^2) / n)
ci_delta <- c(theta_hat - qnorm(0.975) * se_delta,
              theta_hat + qnorm(0.975) * se_delta)
cat("(a) Delta Method CI          : [", round(ci_delta[1],4), ",", round(ci_delta[2],4), "]\n")

# --- (b) STANDARD / HYBRID BOOTSTRAP CI ---
ci_hybrid <- c(theta_hat - qnorm(0.975) * se_boot,
               theta_hat + qnorm(0.975) * se_boot)
cat("(b) Hybrid Bootstrap CI      : [", round(ci_hybrid[1],4), ",", round(ci_hybrid[2],4), "]\n")

# --- (c) BOOTSTRAP-t CI ---
# studentize each resample by ITS OWN delta-method SE
# lambda_b = mean(x_b) is the resample's MLE of the mean, used as plug-in scale
boot_t_stats <- replicate(B, {
  x_b      <- sample(x, n, replace = TRUE)
  theta_b  <- median(x_b)
  lambda_b <- mean(x_b)
  se_b     <- lambda_b / sqrt(n)
  (theta_b - theta_hat) / se_b
})
t_lo <- quantile(boot_t_stats, alpha/2,     na.rm = TRUE)
t_hi <- quantile(boot_t_stats, 1 - alpha/2, na.rm = TRUE)
ci_bt <- c(theta_hat - t_hi * se_delta,
           theta_hat - t_lo * se_delta)
cat("(c) Bootstrap-t CI           : [", round(ci_bt[1],4), ",", round(ci_bt[2],4), "]\n")

# --- (d) BOOTSTRAP PERCENTILE CI ---
ci_bp <- quantile(boot_medians, c(alpha/2, 1 - alpha/2), na.rm = TRUE)
cat("(d) Bootstrap Percentile CI  : [", round(ci_bp[1],4), ",", round(ci_bp[2],4), "]\n")

# --- (e) BIAS-CORRECTED PERCENTILE (BC) CI ---
p0      <- mean(boot_medians < theta_hat)
p0      <- pmax(1e-6, pmin(1 - 1e-6, p0))
z0      <- qnorm(p0)
p_lower <- pnorm(2*z0 + qnorm(alpha/2))
p_upper <- pnorm(2*z0 + qnorm(1 - alpha/2))
ci_bc   <- quantile(boot_medians, c(p_lower, p_upper), na.rm = TRUE)
cat("(e) BC Percentile CI         : [", round(ci_bc[1],4), ",", round(ci_bc[2],4), "]\n")

cat("\nTrue median =", round(true_median,4), "-- check which CIs contain it\n\n")


# ============================================================
# QUESTION 3: NOISY OBSERVATIONS
# T_tilde = max(0, T + N(2, 0.5))   (mean=2, variance=0.5)
# Q3 asks specifically about S_hat(t) [NOT theta_hat itself --
# Q2(ii) was about the median; Q3 reverts to the survival-probability
# estimand from Q2(i)]: S_hat(theta_hat_1/2) = exp(-median(T_tilde)/lambda)
# Compare large-sample normal vs parametric vs non-parametric bootstrap
# ============================================================

cat("============================================================\n")
cat("Q3: NOISY OBSERVATIONS - BOOTSTRAP vs LARGE SAMPLE DIST\n")
cat("============================================================\n\n")

set.seed(123)
n <- 30

true_S <- exp(-true_median / lambda)   # = 0.5, true survival prob at true median

# Generate noisy observations
T_clean <- rexp(n, rate = 1/lambda)
T_tilde <- pmax(0, T_clean + rnorm(n, mean = 2, sd = sqrt(0.5)))

# Estimator: SAME form as Q2 -- S_hat = exp(-median(T_tilde)/lambda)
# lambda is the TRUE known mean of T (=2); noise is a separate measurement issue
theta_hat_noisy <- median(T_tilde)
S_hat_noisy     <- exp(-theta_hat_noisy / lambda)

cat("Sample median of T_tilde :", round(theta_hat_noisy, 4), "\n")
cat("S_hat(theta_hat) (noisy) :", round(S_hat_noisy, 4), "\n")
cat("True S(true median)      :", round(true_S, 4), "\n\n")

# Large-sample SE via delta method (using the noisy-sample median plug-in)
var_median_noisy <- (lambda^2) / n
dS_dtheta_noisy  <- (-1/lambda) * exp(-theta_hat_noisy/lambda)
se_ls            <- sqrt((dS_dtheta_noisy^2) * var_median_noisy)

normal_sample <- rnorm(B, mean = S_hat_noisy, sd = se_ls)

# --- (i) PARAMETRIC BOOTSTRAP ---
# Resample from Exp(rate=1/lambda) [TRUE model for clean T], re-add noise,
# recompute S_hat the same way
boot_S_param <- replicate(B, {
  T_b       <- rexp(n, rate = 1/lambda)
  T_b_noisy <- pmax(0, T_b + rnorm(n, mean = 2, sd = sqrt(0.5)))
  exp(-median(T_b_noisy) / lambda)
})

cat("(i) Parametric Bootstrap:\n")
cat("  Mean S_hat :", round(mean(boot_S_param), 4), "\n")
cat("  SD         :", round(sd(boot_S_param), 4), "\n\n")

# --- (ii) NON-PARAMETRIC BOOTSTRAP ---
# Resample directly from observed noisy T_tilde
boot_S_nonparam <- replicate(B, {
  T_b <- sample(T_tilde, n, replace = TRUE)
  exp(-median(T_b) / lambda)
})

cat("(ii) Non-Parametric Bootstrap:\n")
cat("  Mean S_hat :", round(mean(boot_S_nonparam), 4), "\n")
cat("  SD         :", round(sd(boot_S_nonparam), 4), "\n\n")

cat("Large Sample Normal Approx:\n")
cat("  Mean       :", round(S_hat_noisy, 4), "\n")
cat("  SE         :", round(se_ls, 4), "\n\n")


# ============================================================
# PLOTS
# ============================================================

par(mfrow = c(1, 3))

hist(boot_medians, breaks = 30, col = "lightblue", probability = TRUE,
     main = "Q2(ii): Bootstrap Dist\nof theta_hat (median)",
     xlab = expression(hat(theta)[1/2]))
abline(v = theta_hat,    col = "blue", lwd = 2, lty = 1)
abline(v = true_median,  col = "red",  lwd = 2, lty = 2)
legend("topright", legend = c("theta_hat", "True median"),
       col = c("blue","red"), lty = c(1,2), cex = 0.7)

hist(boot_S_param, breaks = 30, col = rgb(0,0,1,0.4), probability = TRUE,
     main = "Q3(i): Parametric Bootstrap\n(noisy data)",
     xlab = expression(hat(S)(hat(theta)[1/2])),
     xlim = range(c(boot_S_param, true_S)))
curve(dnorm(x, mean = S_hat_noisy, sd = se_ls), add = TRUE, col = "red", lwd = 2)
abline(v = true_S, col = "darkgreen", lwd = 2, lty = 2)
legend("topright", legend = c("Large Sample", "True S"),
       col = c("red","darkgreen"), lty = c(1,2), cex = 0.7)

hist(boot_S_nonparam, breaks = 30, col = rgb(0,1,0,0.4), probability = TRUE,
     main = "Q3(ii): Non-Parametric Bootstrap\n(noisy data)",
     xlab = expression(hat(S)(hat(theta)[1/2])),
     xlim = range(c(boot_S_nonparam, true_S)))
curve(dnorm(x, mean = S_hat_noisy, sd = se_ls), add = TRUE, col = "red", lwd = 2)
abline(v = true_S, col = "darkgreen", lwd = 2, lty = 2)
legend("topright", legend = c("Large Sample", "True S"),
       col = c("red","darkgreen"), lty = c(1,2), cex = 0.7)
par(mfrow = c(1, 1))



# ============ PROBLEM 4 ============
set.seed(42)
N <- 200
B <- 999
R <- 1000

# ── PART 1: Single population ──────────────────────
T_pop <- rlogis(N, location=0, scale=1)

# Jackknife
T_loo  <- sapply(1:N, function(i) median(T_pop[-i]))
var_jk <- ((N-1)/N) * sum((T_loo - mean(T_loo))^2)

# Bootstrap
var_boot <- var(replicate(B, median(sample(T_pop, N, replace=TRUE))))

# Theoretical
f0       <- dlogis(0, location=0, scale=1)
var_theo <- 1/(4 * f0^2 * N)

cat(sprintf("Theoretical = %.6f\n", var_theo))
cat(sprintf("Jackknife   = %.6f\n", var_jk))
cat(sprintf("Bootstrap   = %.6f\n", var_boot))

# ── PART 2: Repeat 1000 times to judge average performance ──
T_jack_var <- numeric(R)
T_boot_var <- numeric(R)
T_med_vals <- numeric(R)

for(i in 1:R){
  T_s           <- rlogis(N, location=0, scale=1)  # fresh population
  T_med_vals[i] <- median(T_s)
  
  T_loo_r       <- sapply(1:N, function(j) median(T_s[-j]))
  T_jack_var[i] <- ((N-1)/N) * sum((T_loo_r - mean(T_loo_r))^2)
  T_boot_var[i] <- var(replicate(B, median(sample(T_s, N, replace=TRUE))))
}

T_emp_var <- var(T_med_vals)

cat(sprintf("\nEmpirical variance     = %.6f\n", T_emp_var))
cat(sprintf("Avg Jackknife variance = %.6f\n", mean(T_jack_var)))
cat(sprintf("Avg Bootstrap variance = %.6f\n", mean(T_boot_var)))
par(mfrow=c(1,1))
# Boxplot
boxplot(T_jack_var, T_boot_var,
        names = c("Jackknife", "Bootstrap"),
        ylab  = "Variance Estimate",
        main  = "Jackknife vs Bootstrap Variance of Sample Median\nLogistic(0,1), N=200, R=1000",
        col   = c("skyblue", "lightgreen"))
abline(h = T_emp_var, col="red",    lwd=2, lty=2)
abline(h = var_theo,  col="purple", lwd=2, lty=3)
legend("topright",
       legend = c("Empirical Variance", "Theoretical Variance"),
       col    = c("red","purple"),
       lwd=2, lty=c(2,3))




# ============ PROBLEM 5 ============
library(MASS)
ci_corr <- function(data, true_rho) {
  n <- nrow(data)
  r <- cor(data[,1], data[,2])
  
  # (i) Fisher Z-transformation
  z_r     <- atanh(r)                              # arctanh(r) = 0.5*log((1+r)/(1-r))
  ci_fisher <- tanh(z_r + c(-1,1) * 1.96/sqrt(n-3))
  
  # Bootstrap distribution of r
  boot_r <- replicate(999, {
    idx <- sample(n, replace=TRUE)
    cor(data[idx,1], data[idx,2])
  })
  
  # (ii) Percentile bootstrap
  ci_perc <- quantile(boot_r, c(0.025, 0.975))
  
  # (iii) BC percentile
  z0      <- qnorm(mean(boot_r < r))
  ci_bc   <- quantile(boot_r, pnorm(2*z0 + c(-1,1)*1.96))
  
  cat(sprintf("True rho: %.4f | Sample r: %.4f\n", true_rho, r))
  cat("Fisher CI:     ", round(ci_fisher, 4), "\n")
  cat("Percentile CI: ", round(ci_perc,   4), "\n")
  cat("BC CI:         ", round(ci_bc,     4), "\n\n")
}

# (a) Bivariate Normal, rho = 0.7
cat("=== (a) rho = 0.7 ===\n")
set.seed(42)
data_a <- mvrnorm(30, c(0,0), matrix(c(1,0.7,0.7,1), 2, 2))
ci_corr(data_a, 0.7)

# (b) Mixture: 0.7*N2(0,0,1,1,0.7) + 0.3*N2(3,3,1,1,-0.7)
# True rho via law of total covariance:
# E[X]=0.9, Var(X)=2.89, Cov(X,Y)=2.17, rho=2.17/2.89=0.7509
cat("=== (b) Mixture, true rho = 0.7509 ===\n")
set.seed(42)

# FIX: draw component membership per-observation (correct mixture sampling)
n_total <- 30
comp    <- rbinom(n_total, 1, 0.7)          # 1 = component 1, 0 = component 2
n1      <- sum(comp)
n2      <- n_total - n1

data_b <- rbind(
  mvrnorm(n1, c(0,0), matrix(c(1, 0.7, 0.7, 1), 2, 2)),
  mvrnorm(n2, c(3,3), matrix(c(1,-0.7,-0.7, 1), 2, 2))
)
# Shuffle rows so components are not in blocks
data_b <- data_b[sample(n_total), ]
ci_corr(data_b, 0.7509)





# ============ PROBLEM 6 ============
set.seed(42)
n    <- 200
x    <- runif(n, 0, 20)
xbar <- mean(x)
Sxx  <- sum((x - xbar)^2)

err_list <- list(
  "(i)   N(0,1)"          = rnorm(n),
  "(ii)  N(0,x^2)"        = rnorm(n, sd=x),          # heteroscedastic
  "(iii) Beta(0.5,0.5)"   = rbeta(n, 0.5, 0.5) - 0.5,
  "(iv)  Mixture"         = ifelse(                   # (7/15)N(0,16)+(8/15)centred Exp(1)
    runif(n) < 7/15,
    rnorm(n, 0, 4),
    rexp(n) - 1)
)

for(nm in names(err_list)) {
  y    <- 1.5 + 7.5*x + err_list[[nm]]
  b1   <- sum((x-xbar)*(y-mean(y))) / Sxx
  b0   <- mean(y) - b1*xbar
  yhat <- b0 + b1*x
  e    <- y - yhat
  h    <- 1/n + (x-xbar)^2/Sxx
  
  # (a) Delete-1 Jackknife: refit leaving obs i out
  b1_jk <- sapply(1:n, function(i) {
    xi <- x[-i]; yi <- y[-i]
    xbi <- mean(xi)
    sum((xi-xbi)*(yi-mean(yi))) / sum((xi-xbi)^2)
  })
  se_jk <- sqrt(((n-1)/n) * sum((b1_jk - mean(b1_jk))^2))
  
  # (b) Wu's Jackknife: uses leverage-adjusted residuals
  # beta1_(i) ≈ beta1 - (xi - xbar)*e_tilde_i / Sxx
  # where e_tilde_i = e_i / (1 - h_ii)  [internally studentized]
  e_tilde <- e / (1 - h)
  b1_wu   <- b1 - (x - xbar) * e_tilde / Sxx
  se_wu   <- sqrt(((n-1)/n) * sum((b1_wu - mean(b1_wu))^2))
  
  # (c) Paired bootstrap: resample (yi, xi) pairs — valid under ALL error structures
  b1_pair <- replicate(499, {
    idx <- sample(n, replace=TRUE)
    xi  <- x[idx]; yi <- y[idx]
    xbi <- mean(xi)
    sum((xi-xbi)*(yi-mean(yi))) / sum((xi-xbi)^2)
  })
  se_pair <- sd(b1_pair)
  
  # (d) Residual bootstrap: fix x, resample residuals
  # Valid under homoscedasticity (i); shown here for ALL cases to compare empirically
  # Under heteroscedasticity (ii)-(iv) this will underestimate SE — that's the point
  b1_res <- replicate(499, {
    ystar <- yhat + sample(e, n, replace=TRUE)
    sum((x-xbar)*(ystar-mean(ystar))) / Sxx
  })
  se_res <- sd(b1_res)
  
  cat(sprintf("%s\n  JK: %.4f  Wu: %.4f  Paired: %.4f  Resid: %.4f\n",
              nm, se_jk, se_wu, se_pair, se_res))
}








