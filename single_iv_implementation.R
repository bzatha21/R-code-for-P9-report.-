# ---------------------------------------------------------
# Black–Scholes Implied Volatility in R
# ---------------------------------------------------------

# Market inputs
V_market <- 2      # market option price
K        <- 120    # strike
tau      <- 1      # time-to-maturity
r        <- 0.05   # interest rate
S0       <- 100    # today's stock price
sigmaInit <- 0.25  # initial volatility guess
CP       <- "c"    # "c" for call, "p" for put

# Black–Scholes call/put option price
BS_Call_Option_Price <- function(CP, S0, K, sigma, tau, r) {
  d1 <- (log(S0 / K) + (r + 0.5 * sigma^2) * tau) / (sigma * sqrt(tau))
  d2 <- d1 - sigma * sqrt(tau)
  
  CP_low <- tolower(CP)
  if (CP_low == "c" || CP_low == "1") {
    value <- pnorm(d1) * S0 - pnorm(d2) * K * exp(-r * tau)
  } else if (CP_low == "p" || CP_low == "-1") {
    value <- pnorm(-d2) * K * exp(-r * tau) - pnorm(-d1) * S0
  } else {
    stop("CP must be 'c'/'1' for call or 'p'/'-1' for put.")
  }
  return(value)
}

# Vega dV/dsigma
dV_dsigma <- function(S0, K, sigma, tau, r) {
  d2 <- (log(S0 / K) + (r - 0.5 * sigma^2) * tau) / (sigma * sqrt(tau))
  value <- K * exp(-r * tau) * dnorm(d2) * sqrt(tau)
  return(value)
}

# Implied volatility via Newton–Raphson
ImpliedVolatility <- function(CP, S0, K, sigma, tau, r, V_market) {
  error <- 1e10
  iter  <- 1
  maxIter <- 100
  
  optPrice <- function(s) BS_Call_Option_Price(CP, S0, K, s, tau, r)
  vega     <- function(s) dV_dsigma(S0, K, s, tau, r)
  
  while (error > 1e-9 && iter <= maxIter) {
    g      <- optPrice(sigma) - V_market
    g_prim <- vega(sigma)
    
    sigma_new <- sigma - g / g_prim
    
    error <- abs(g)      # or abs(sigma_new - sigma)
    sigma <- sigma_new
    
    cat(sprintf("iteration %d with error = %.12f\n", iter, error))
    iter <- iter + 1
  }
  
  if (iter > maxIter) {
    warning("Max iterations reached before convergence.")
  }
  return(sigma)
}

# Run the solver
sigma_imp <- ImpliedVolatility(CP, S0, K, sigmaInit, tau, r, V_market)

msg <- sprintf(
  "Implied volatility for CallPrice = %g, strike K = %g,\n  maturity T = %g, interest rate r = %g, initial stock S0 = %g\n  equals sigma_imp = %.7f",
  V_market, K, tau, r, S0, sigma_imp
)
cat(msg, "\n\n")

# Check
val <- BS_Call_Option_Price(CP, S0, K, sigma_imp, tau, r)
cat(sprintf("Option Price for implied volatility of %.7f is equal to %g\n",
            sigma_imp, val))

#For plot
# Volatility range
sigma_grid <- seq(0.01, 1.0, length.out = 200)

# Black–Scholes prices for each volatility
price_grid <- sapply(
  sigma_grid,
  function(s) BS_Call_Option_Price(CP, S0, K, s, tau, r)
)

plot(
  sigma_grid, price_grid,
  type = "l",
  lwd = 2,
  col = "blue",
  xlab = expression(sigma),
  ylab = "Option Price",
  main = "Implied Volatility via Black–Scholes"
)

# Market price (horizontal line)
abline(h = V_market, col = "red", lwd = 2, lty = 2)

# Implied volatility (vertical line)
abline(v = sigma_imp, col = "darkgreen", lwd = 2, lty = 2)

# Legend
legend(
  "topleft",
  legend = c(
    "B&S Price",
    "Market Price",
    "IV"
  ),
  col = c("blue", "red", "darkgreen"),
  lty = c(1, 2, 2),
  lwd = 2
)

