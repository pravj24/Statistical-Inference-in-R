## Praval VSS Jiddu | Roll No. 240789 | Dataset : fort.83

x <- c(0.228, 1.043, 1.749, 1.325, 0.560, 1.693, 2.560, 1.262,
       1.718, 1.331, 5.018, 1.027, 2.408, 2.689, 3.699, 2.590,
       0.411, 1.836, 1.877, 3.143, 1.789, 0.401, 3.106, 0.317,
       0.718, 0.693, 3.355, 0.721, 0.493, 1.470, 1.785, 1.009,
       0.506, 1.811, 0.877)
n <- length(x)   

log_lik <- function(alp, lam) {
  v <- 1 - exp(-lam * x)
  if (any(v <= 0) || alp <= 0 || lam <= 0) return(-Inf)
  n*log(alp) + n*log(lam) - lam*sum(x) + (alp-1)*sum(log(v))
}

grad <- function(obs, alp, lam) { #gradient
  e <- exp(-lam * obs)
  v <- 1 - e
  s_alp <- n/alp + sum(log(v))
  s_lam <- n/lam - sum(obs) + (alp - 1)*sum(obs*e/v)
  c(s_alp, s_lam)
}

hess <- function(obs, alp, lam) {
  e <- exp(-lam * obs)
  v <- 1 - e
  H11 <- -n / alp^2
  H12 <- sum(obs * e / v)
  H22 <- -n/lam^2 - (alp - 1)*sum(obs^2 * e / v^2)
  matrix(c(H11, H12, H12, H22), nrow = 2)
}

newton2d <- function(obs, alp0, lam0, tol = 1e-8, max_iter = 1000, track = FALSE) {
  theta <- c(alp0, lam0)
  
  if (track) {
    cat(sprintf("\n%-5s  %-12s  %-12s  %-12s\n", "Iter", "alpha", "lambda", "||score||"))
    cat(strrep("-", 46), "\n")
  }
  
  for (i in seq_len(max_iter)) {
    g     <- grad(obs, theta[1], theta[2])
    H     <- hess(obs, theta[1], theta[2])
    gnorm <- sqrt(sum(g^2))
    
    if (track)
      cat(sprintf("%-5d  %-12.6f  %-12.6f  %-12.4e\n", i, theta[1], theta[2], gnorm))
    
    # gradient norm at zero means we are at a stationary point
    if (gnorm < tol) {
      if (track) cat(strrep("-", 46), "\n")
      return(list(alp = theta[1], lam = theta[2], iters = i, ok = TRUE))
    }
    
    step      <- tryCatch(solve(H, g), error = function(e) rep(NA, 2))
    if (any(is.na(step))) break   # singular hessian — give up
    
    theta_new <- theta - step
    
    while (any(theta_new <= 0)) theta_new <- (theta + theta_new) / 2
    
    if (sqrt(sum((theta_new - theta)^2)) < tol) {
      if (track) cat(strrep("-", 46), "\n")
      return(list(alp = theta_new[1], lam = theta_new[2], iters = i, ok = TRUE))
    }
    theta <- theta_new
  }
  list(alp = theta[1], lam = theta[2], iters = max_iter, ok = FALSE)
}

## MLEs
lam0 <- 1 / mean(x)
alp0 <- 1.0

fit     <- newton2d(x, alp0, lam0, track = TRUE)
alp_mle <- fit$alp
lam_mle <- fit$lam

cat(sprintf("Converged in %d iterations  |  alpha = %.6f  lambda = %.6f\n\n",
            fit$iters, alp_mle, lam_mle))

## asymptotic CIs 
fish   <- -hess(x, alp_mle, lam_mle)
vcov   <- solve(fish)
z      <- qnorm(0.975)
ci_alp_f <- alp_mle + c(-1, 1) * z * sqrt(vcov[1, 1])
ci_lam_f <- lam_mle + c(-1, 1) * z * sqrt(vcov[2, 2])

## non-parametric bootstrap
set.seed(1987)
B        <- 1000
bsalp_np <- numeric(B)
bslam_np <- numeric(B)

for (i in seq_len(B)) {
  xs  <- sample(x, size = n, replace = TRUE)
  res <- tryCatch(
    newton2d(xs, alp_mle, lam_mle),
    error = function(e) list(alp = NA, lam = NA)
  )
  bsalp_np[i] <- res$alp
  bslam_np[i] <- res$lam
}
ok_np     <- !is.na(bslam_np)
ci_alp_np <- quantile(bsalp_np[ok_np], c(0.025, 0.975))
ci_lam_np <- quantile(bslam_np[ok_np], c(0.025, 0.975))

##parametric bootstrap
set.seed(1987)

bsalp_p <- numeric(B)
bslam_p <- numeric(B)

for (i in seq_len(B)) {
  y   <- rbeta(n, alp_mle, 1)
  xs  <- -log(1 - y) / lam_mle
  res <- tryCatch(
    newton2d(xs, alp_mle, lam_mle),
    error = function(e) list(alp = NA, lam = NA)
  )
  bsalp_p[i] <- res$alp
  bslam_p[i] <- res$lam
}
ok_p     <- !is.na(bslam_p)
ci_alp_p <- quantile(bsalp_p[ok_p], c(0.025, 0.975))
ci_lam_p <- quantile(bslam_p[ok_p], c(0.025, 0.975))

##  results 
cat(sprintf("  MLEs :  alpha = %.6f     lambda = %.6f\n\n", alp_mle, lam_mle))
cat(sprintf("  %-26s  alpha 95%% CI          lambda 95%% CI\n", "Method"))
cat(sprintf("  %-26s  (%.4f, %.4f)      (%.4f, %.4f)\n",
            "Asymptotic (Fisher)", ci_alp_f[1], ci_alp_f[2], ci_lam_f[1], ci_lam_f[2]))
cat(sprintf("  %-26s  (%.4f, %.4f)      (%.4f, %.4f)\n",
            "Parametric Bootstrap", ci_alp_p[1], ci_alp_p[2], ci_lam_p[1], ci_lam_p[2]))
cat(sprintf("  %-26s  (%.4f, %.4f)      (%.4f, %.4f)\n",
            "Non-Parametric Bootstrap", ci_alp_np[1], ci_alp_np[2], ci_lam_np[1], ci_lam_np[2]))


