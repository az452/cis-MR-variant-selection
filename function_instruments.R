# F-statistics, R-squared, and Adjusted R-squared calculations using summary data

# inputs
# bx = p-vector of beta coefficients for genetic variant-exposure associations
# sx = p-vector of standard errors for genetic variant-exposure associations
# ld = p x p genetic variant correlation matrix
# n = sample size

# definition of instruments() function for accurate computation
instruments <- function(bx, sx, ld, n) {
  p <- length(bx)
  # exposure quantities of interest
  ax <- 1 / ((n * sx^2) + bx^2)
  Ax <- (sqrt(ax) %*% t(sqrt(ax))) * ld
  Bx <- ax * bx
  SigX <- solve(Ax) * (1 - as.numeric(t(Bx) %*% solve(Ax) %*% Bx)); SigX <- SigX * (1 / n)
  gamX_est <- as.vector(solve(Ax) %*% Bx)
  
  # F-test statistic
  fstat = as.numeric(t(gamX_est) %*% solve(SigX) %*% gamX_est) / p
  
  # R-squared statistic
  rsquared = (p*fstat) / (n-p-1 + (p * fstat))
  
  # adjusted R-squared statistic
  adj.rsquared = 1 - (((1 - rsquared) * (n - 1)) / (n - p - 1))
  
  res.list <- list("fstat" = fstat, "Rsq" = rsquared, "adj.Rsq" = adj.rsquared)
  return(res.list)
}


# example
# library(MendelianRandomization)
# instruments(bx=ldlc,sx=ldlcse,ld=diag(length(ldlc)),n=100000)
