
############################################################
# 1) Black–Scholes pricing and Vega (dV/dsigma)
############################################################

# Black–Scholes European option price (call or put)
BS_Call_Option_Price <- function(CP, S0, K, sigma, tau, r) {
  # d1 and d2 are the standard BS terms
  d1 <- (log(S0 / K) + (r + 0.5 * sigma^2) * tau) / (sigma * sqrt(tau))
  d2 <- d1 - sigma * sqrt(tau)
  
  # Normalize option type
  CP_low <- tolower(CP)
  
  # Call price
  if (CP_low == "c" || CP_low == "1") {
    value <- pnorm(d1) * S0 - pnorm(d2) * K * exp(-r * tau)
    # Put price (via put formula)
  } else if (CP_low == "p" || CP_low == "-1") {
    value <- pnorm(-d2) * K * exp(-r * tau) - pnorm(-d1) * S0
  } else {
    stop("CP must be 'c'/'1' for call or 'p'/'-1' for put.")
  }
  return(value)
}

# Vega: derivative of option price w.r.t. sigma
dV_dsigma <- function(S0, K, sigma, tau, r) {
  # Here we use d2 as in your original code
  d2 <- (log(S0 / K) + (r - 0.5 * sigma^2) * tau) / (sigma * sqrt(tau))
  value <- K * exp(-r * tau) * dnorm(d2) * sqrt(tau)
  return(value)
}


############################################################
# 2) Implied volatility via Newton–Raphson
############################################################

ImpliedVolatility <- function(CP, S0, K, sigma_init, tau, r, V_market) {
  # Start from initial guess
  sigma   <- sigma_init
  error   <- 1.0          # initial error (model - market)
  iter    <- 0
  maxIter <- 100          # max number of Newton iterations
  
  while (error > 1e-8 && iter < maxIter) {
    # Current model price at sigma
    price <- BS_Call_Option_Price(CP, S0, K, sigma, tau, r)
    
    # Vega at current sigma
    vega  <- dV_dsigma(S0, K, sigma, tau, r)
    
    # Avoid division by extremely small vega (optional, still pure Newton)
    if (abs(vega) < 1e-8) {
      # If vega is too small, further Newton steps are unreliable
      break
    }
    
    # Newton step: g = model - market
    g <- price - V_market
    sigma_new <- sigma - g / vega
    
    # Update error and sigma
    error <- abs(g)
    sigma <- sigma_new
    iter  <- iter + 1
  }
  
  # Return last sigma (might be slightly off if did not fully converge,
  # but for your grid it should converge well)
  return(sigma)
}


############################################################
# 3) Parameters and (K, T) grid
############################################################

S0 <- 100       # current stock price
r  <- 0.05      # risk-free rate
CP <- "c"       # option type: "c" for call, "p" for put

# Strikes and maturities for the grid
K_vec <- seq(80, 120, by = 5)   # 80, 85, ..., 120
T_vec <- seq(0.25, 2, by = 0.25)# 2 years in quarterly increments

# "True" IV surface just to create synthetic market data
true_iv_fun <- function(K, T) {
  # log-moneyness
  m  <- log(K / S0)
  
  # base level with mild term structure
  base  <- 0.20 + 0.03 * (T - 1)
  
  # symmetric smile in log-moneyness
  smile <- 0.30 * m^2
  
  # total "true" IV
  base + smile
}


############################################################
# 4) Build grid and compute synthetic prices + implied vols
############################################################

# Create all combinations of (K, T)
grid <- expand.grid(
  K = K_vec,
  T = T_vec
)

# True IV at each (K, T) from our chosen function
grid$IV_true <- mapply(true_iv_fun, grid$K, grid$T)

# "Market" call prices generated from the true IV surface
grid$Price <- mapply(function(K, T, iv) {
  BS_Call_Option_Price(CP, S0, K, iv, T, r)
}, grid$K, grid$T, grid$IV_true)

# Recover implied vol using Newton–Raphson, starting from 0.20
sigma_init <- 0.20

grid$IV_imp <- mapply(function(K, T, price) {
  ImpliedVolatility(CP, S0, K, sigma_init, T, r, price)
}, grid$K, grid$T, grid$Price)


############################################################
# 5) Plot IV smiles (IV vs strike for each maturity)
############################################################

colors_smile <- rainbow(length(T_vec))

plot(NA,
     xlim = range(K_vec),
     ylim = range(grid$IV_imp),
     xlab = "Strike K",
     ylab = "Implied Volatility",
     main = "Implied Volatility Smiles (Newton–Raphson)")

# Optional: mark ATM (S0) with a vertical line
abline(v = S0, lty = 2, col = "grey")

# For each maturity, plot IV as function of K
for (i in seq_along(T_vec)) {
  T0  <- T_vec[i]
  idx <- which(grid$T == T0)
  lines(grid$K[idx], grid$IV_imp[idx],
        type = "b", col = colors_smile[i])
}

legend("topleft",
       legend = paste("T =", T_vec),
       col = colors_smile, lty = 1, pch = 1)


############################################################
# 6) Plot IV vs maturity (term structure) for each strike
############################################################

colors_term <- rainbow(length(K_vec))

plot(NA,
     xlim = range(T_vec),
     ylim = range(grid$IV_imp),
     xlab = "Maturity T",
     ylab = "Implied Volatility",
     main = "Term Structure of Implied Volatility")

# For each strike, plot IV as function of T
for (i in seq_along(K_vec)) {
  K0  <- K_vec[i]
  idx <- which(grid$K == K0)
  lines(grid$T[idx], grid$IV_imp[idx],
        type = "b", col = colors_term[i])
}

legend("topleft",
       legend = paste("K =", K_vec),
       col = colors_term, lty = 1, pch = 1)


############################################################
# 7) Build IV matrix and plot 3D surface
############################################################

# IV_mat[i, j] corresponds to IV at K_vec[i], T_vec[j]
IV_mat <- matrix(NA_real_, nrow = length(K_vec), ncol = length(T_vec))

for (i in seq_along(K_vec)) {
  for (j in seq_along(T_vec)) {
    idx <- which(grid$K == K_vec[i] & grid$T == T_vec[j])
    IV_mat[i, j] <- grid$IV_imp[idx]
  }
}
print(IV_mat)
# 3D surface limits (ignore any NA, though you shouldn't have any here)
zlim <- range(IV_mat, na.rm = TRUE)

persp(x = K_vec,
      y = T_vec,
      z = IV_mat,
      theta = 40, phi = 25,
      xlab = "Strike K",
      ylab = "Maturity T",
      zlab = "Implied Volatility",
      main = "Implied Volatility Surface (Newton–Raphson)",
      ticktype = "detailed",
      expand = 0.6,
      zlim = zlim)


############################################################
# 8) Use IV_mat to compute Black–Scholes prices
############################################################

# Price_mat[i, j] will be BS price at
# strike = K_vec[i], maturity = T_vec[j],
# using implied vol = IV_mat[i, j]

Price_mat <- matrix(NA_real_,
                    nrow = length(K_vec),
                    ncol = length(T_vec))

for (i in seq_along(K_vec)) {
  for (j in seq_along(T_vec)) {
    sigma_ij <- IV_mat[i, j]  # implied vol from the IV surface
    K_ij     <- K_vec[i]
    T_ij     <- T_vec[j]
    
    Price_mat[i, j] <- BS_Call_Option_Price(
      CP, S0, K_ij, sigma_ij, T_ij, r
    )
  }
}

# Label rows/columns for a clearer table printout
rownames(Price_mat) <- paste0("K=", K_vec)
colnames(Price_mat) <- paste0("T=", T_vec)

print(Price_mat)

############################################################
# 9) Stochastic simulation of S_t under Black–Scholes
############################################################

set.seed(123)  # for reproducibility

# --- Simulation parameters ---
S0      <- 100      # initial stock price
r       <- 0.05     # risk-free rate
sigma   <- 0.20     # volatility 
T_final <- 2        # Years.
T_vec <- seq(from = 0.25, to = T_final, length.out = 10)
n_steps <- 252      # number of time steps (e.g. 252 trading days)
n_paths <- 10       # number of simulated paths (for plotting)

dt <- T_final / n_steps     # time step size

# Matrix to store paths: rows = time steps, cols = different paths
S_paths <- matrix(NA_real_, nrow = n_steps + 1, ncol = n_paths)
S_paths[1, ] <- S0          # all paths start at S0

# Simulate paths using exact GBM step
for (t in 1:n_steps) {
  Z <- rnorm(n_paths)  # n_paths standard normals
  S_paths[t + 1, ] <- S_paths[t, ] *
    exp((r - 0.5 * sigma^2) * dt + sigma * sqrt(dt) * Z)
}

# Time grid (for plotting)
time_grid <- seq(0, T_final, length.out = n_steps + 1)

# Plot a few sample paths
matplot(time_grid, S_paths, type = "l", lty = 1,
        xlab = "Time (years)", ylab = "Stock price",
        main = "Simulated Stock Price Paths (GBM)")
abline(h = S0, lty = 2, col = "grey")


############################################################
# 10) Monte Carlo pricing of a European call from simulated paths
############################################################

K <- 100          # strike
T_mat <- T_final  # maturity = simulation horizon

# Terminal prices S_T from each path
S_T <- S_paths[n_steps + 1, ]

# Payoff of a call option at maturity
payoffs <- pmax(S_T - K, 0)

# Discounted Monte Carlo estimator of the price
price_MC <- exp(-r * T_mat) * mean(payoffs)

# Black–Scholes analytical price for comparison
price_BS <- BS_Call_Option_Price("c", S0, K, sigma, T_mat, r)

cat("Monte Carlo price  :", price_MC, "\n")
cat("Black–Scholes price:", price_BS, "\n")
cat("Difference         :", price_MC - price_BS, "\n")


# Choose K and T from your earlier grid
K_sim  <- 100
T_sim  <- 1

# Find the implied volatility at (K_sim, T_sim)
idx <- which(grid$K == K_sim & grid$T == T_sim)
sigma_sim <- grid$IV_imp[idx]

cat("Using implied vol sigma_sim =", sigma_sim, "\n")

# Re-run a simulation with this sigma
sigma <- sigma_sim
T_final <- T_sim
dt <- T_final / n_steps
S_paths[1, ] <- S0

for (t in 1:n_steps) {
  Z <- rnorm(n_paths)
  S_paths[t + 1, ] <- S_paths[t, ] *
    exp((r - 0.5 * sigma^2) * dt + sigma * sqrt(dt) * Z)
}

S_T <- S_paths[n_steps + 1, ]
payoffs <- pmax(S_T - K_sim, 0)
price_MC <- exp(-r * T_sim) * mean(payoffs)
price_BS <- BS_Call_Option_Price("c", S0, K_sim, sigma_sim, T_sim, r)

cat("Monte Carlo price  :", price_MC, "\n")
cat("Black–Scholes price:", price_BS, "\n")

