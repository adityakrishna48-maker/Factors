# ============================================================
# Barra Factor Model: Idiosyncratic & Total Risk Calculation
# ============================================================
#
# In a factor model, asset returns are decomposed as:
#   r = X * f + epsilon
#
# where:
#   r       = (N x 1) vector of asset returns
#   X       = (N x K) matrix of factor exposures (loadings)
#   f       = (K x 1) vector of factor returns
#   epsilon = (N x 1) vector of idiosyncratic (specific) returns
#
# The covariance structure is:
#   Cov(r) = X * F * X' + D
#
# where:
#   F = (K x K) factor covariance matrix
#   D = (N x N) diagonal matrix of idiosyncratic variances
#
# For a portfolio with weights h (N x 1):
#   Total Variance      = h' * (X*F*X' + D) * h
#   Factor Variance     = h' * X * F * X' * h
#   Idio Variance       = h' * D * h
#   Total Risk          = sqrt(Total Variance)      [annualised if daily: * sqrt(252)]
#   Factor Risk         = sqrt(Factor Variance)
#   Idio Risk           = sqrt(Idio Variance)
# ============================================================


# ------------------------------------------------------------
# Helper: annualise a daily variance
# ------------------------------------------------------------
annualise <- function(variance, periods_per_year = 252) {
  sqrt(variance * periods_per_year)
}


# ------------------------------------------------------------
# Core function: compute risk decomposition
#
# Args:
#   h        : numeric vector of portfolio weights (length N)
#   X        : (N x K) factor exposure matrix
#   F_cov    : (K x K) factor covariance matrix (daily)
#   idio_var : numeric vector of idiosyncratic variances (length N, daily)
#   annualise_output : if TRUE, convert to annualised % values
#
# Returns a named list with variance and risk components.
# ------------------------------------------------------------
calculate_risk <- function(h, X, F_cov, idio_var,
                           annualise_output = TRUE) {

  # ---- input validation ----
  N <- length(h)
  K <- ncol(X)

  stopifnot(
    "h and X must have the same number of rows" = nrow(X) == N,
    "F_cov must be a square K x K matrix"       = all(dim(F_cov) == K),
    "idio_var must have length N"               = length(idio_var) == N,
    "idio_var values must be non-negative"      = all(idio_var >= 0)
  )

  # ---- factor (systematic) variance ----
  Xh            <- as.vector(X %*% h)        # K x 1 : portfolio's factor exposure
  factor_var    <- as.numeric(t(Xh) %*% F_cov %*% Xh)

  # ---- idiosyncratic variance ----
  idio_var_port <- as.numeric(crossprod(h^2, idio_var))   # h' D h  (D diagonal)

  # ---- total variance ----
  total_var <- factor_var + idio_var_port

  # ---- convert to risk (volatility) ----
  scale <- if (annualise_output) sqrt(252) else 1

  result <- list(
    # variances (daily)
    total_variance  = total_var,
    factor_variance = factor_var,
    idio_variance   = idio_var_port,

    # risk = volatility (annualised if requested)
    total_risk      = sqrt(total_var)  * scale,
    factor_risk     = sqrt(factor_var) * scale,
    idio_risk       = sqrt(idio_var_port) * scale,

    # share of variance explained by each source
    factor_share    = factor_var   / total_var,
    idio_share      = idio_var_port / total_var,

    annualised      = annualise_output
  )

  class(result) <- "RiskDecomposition"
  result
}


# ------------------------------------------------------------
# Print method for RiskDecomposition
# ------------------------------------------------------------
print.RiskDecomposition <- function(x, digits = 4, ...) {
  unit <- if (x$annualised) "Annualised %" else "Daily (raw)"
  cat("=== Risk Decomposition (", unit, ") ===\n", sep = "")
  cat(sprintf("  Total Risk   : %.4f\n", x$total_risk))
  cat(sprintf("  Factor Risk  : %.4f  (%.1f%% of variance)\n",
              x$factor_risk, x$factor_share * 100))
  cat(sprintf("  Idio Risk    : %.4f  (%.1f%% of variance)\n",
              x$idio_risk,   x$idio_share   * 100))
  invisible(x)
}


# ============================================================
# Example usage
# ============================================================
example_risk_calculation <- function() {

  set.seed(42)

  N <- 50   # assets
  K <- 5    # factors (e.g., Market, Size, Value, Momentum, Quality)

  # ---- factor exposures (standardised z-scores) ----
  X <- matrix(rnorm(N * K), nrow = N, ncol = K)
  colnames(X) <- c("Market", "Size", "Value", "Momentum", "Quality")
  rownames(X) <- paste0("Asset_", seq_len(N))

  # ---- factor covariance matrix (daily) ----
  # Build a realistic PSD matrix from random factor returns
  factor_returns <- matrix(rnorm(500 * K, mean = 0, sd = 0.01),
                            nrow = 500, ncol = K)
  F_cov <- cov(factor_returns)          # K x K

  # ---- idiosyncratic variances (daily) ----
  # Typical daily specific vol ~ 1-3%, so variance ~ (0.01-0.03)^2
  idio_vol <- runif(N, min = 0.008, max = 0.025)
  idio_var  <- idio_vol^2

  # ---- equal-weight portfolio ----
  h_equal <- rep(1 / N, N)

  cat("--- Equal-Weight Portfolio ---\n")
  risk_equal <- calculate_risk(h_equal, X, F_cov, idio_var)
  print(risk_equal)
  cat("\n")

  # ---- concentrated portfolio (top 5 assets) ----
  h_concentrated        <- numeric(N)
  h_concentrated[1:5]   <- 0.2
  cat("--- Concentrated Portfolio (5 equal-weight assets) ---\n")
  risk_conc <- calculate_risk(h_concentrated, X, F_cov, idio_var)
  print(risk_conc)
  cat("\n")

  # ---- long-short portfolio ----
  h_ls        <- numeric(N)
  h_ls[1:10]  <-  0.1   # long top 10
  h_ls[41:50] <- -0.1   # short bottom 10
  cat("--- Long-Short Portfolio ---\n")
  risk_ls <- calculate_risk(h_ls, X, F_cov, idio_var)
  print(risk_ls)

  invisible(list(equal = risk_equal, concentrated = risk_conc, long_short = risk_ls))
}


# ============================================================
# Asset-level (stock) idio and total risk
# (useful when you want per-stock numbers, not portfolio level)
# ============================================================
asset_risk <- function(X, F_cov, idio_var, annualise_output = TRUE) {
  # Full covariance matrix: Sigma = X F X' + D
  Sigma     <- X %*% F_cov %*% t(X) + diag(idio_var)
  total_var <- diag(Sigma)

  # Factor contribution to each asset's variance
  factor_cov <- X %*% F_cov %*% t(X)
  factor_var <- diag(factor_cov)

  scale <- if (annualise_output) sqrt(252) else 1

  data.frame(
    asset        = rownames(X),
    total_risk   = sqrt(total_var)  * scale,
    factor_risk  = sqrt(factor_var) * scale,
    idio_risk    = sqrt(idio_var)   * scale,
    idio_share   = idio_var / total_var,
    factor_share = factor_var / total_var
  )
}


# ============================================================
# Run example when script is executed directly
# ============================================================
if (!interactive() || identical(Sys.getenv("RUN_EXAMPLE"), "1")) {
  results <- example_risk_calculation()

  cat("\n--- Per-Asset Risk (first 10 assets) ---\n")
  set.seed(42)
  N <- 50; K <- 5
  X <- matrix(rnorm(N * K), nrow = N, ncol = K)
  colnames(X) <- c("Market", "Size", "Value", "Momentum", "Quality")
  rownames(X) <- paste0("Asset_", seq_len(N))
  factor_returns <- matrix(rnorm(500 * K, mean = 0, sd = 0.01), nrow = 500)
  F_cov   <- cov(factor_returns)
  idio_var <- runif(N, min = 0.008, max = 0.025)^2

  asset_df <- asset_risk(X, F_cov, idio_var)
  print(head(asset_df, 10), digits = 4)
}
