############################################################
# Bitcoin Volatility Forecast using GJR-GARCH(1,1)
# Distribution: Student-t
# Data source: Yahoo Finance
############################################################

# -------------------------
# 1. Install packages (run once)
# -------------------------
# install.packages(c("quantmod", "rugarch", "tseries"))

# -------------------------
# 2. Load libraries
# -------------------------
library(quantmod)
library(rugarch)
library(tseries)

# -------------------------
# 3. Download BTC price data
# -------------------------
getSymbols("BTC-USD", src = "yahoo", from = "2021-01-01")

# -------------------------
# 4. Compute daily log returns
# -------------------------
btc_prices  <- Cl(`BTC-USD`)
btc_returns <- diff(log(btc_prices))
btc_returns <- na.omit(btc_returns)

# -------------------------
# 5. ARCH effect test (optional)
# -------------------------
arch_test <- ArchTest(btc_returns, lags = 12)
print(arch_test)

# -------------------------
# 6. Specify GJR-GARCH(1,1) model
# -------------------------
spec <- ugarchspec(
  variance.model = list(
    model = "gjrGARCH",
    garchOrder = c(1, 1)
  ),
  mean.model = list(
    armaOrder = c(0, 0),
    include.mean = TRUE
  ),
  distribution.model = "std"   # Student-t distribution
)

# -------------------------
# 7. Fit the model
# -------------------------
fit <- ugarchfit(
  spec   = spec,
  data   = btc_returns,
  solver = "hybrid"
)

# Print model summary
show(fit)

# -------------------------
# 8. Forecast tomorrow's volatility
# -------------------------
forecast <- ugarchforecast(
  fit,
  n.ahead = 1
)

# Extract daily volatility (sigma)
daily_vol <- sigma(forecast)

# -------------------------
# 9. Convert to percentage terms
# -------------------------
daily_vol_pct <- daily_vol * 100

# -------------------------
# 10. Annualize volatility (optional)
# -------------------------
annual_vol_pct <- daily_vol_pct * sqrt(365)

# -------------------------
# 11. Output results
# -------------------------
cat("\n---------------------------------\n")
cat("BTC Volatility Forecast\n")
cat("---------------------------------\n")
cat("Expected DAILY volatility (%):", round(daily_vol_pct, 2), "\n")
cat("Expected ANNUAL volatility (%):", round(annual_vol_pct, 2), "\n")
cat("---------------------------------\n")


# -------------------------
# 12. Implied price range for tomorrow
# -------------------------

# Last observed closing price
last_price <- as.numeric(tail(btc_prices, 1))

# 68% probability range (±1σ)
price_max_68 <- last_price * exp(daily_vol)
price_min_68 <- last_price * exp(-daily_vol)

# 95% probability range (±2σ)
price_max_95 <- last_price * exp(2 * daily_vol)
price_min_95 <- last_price * exp(-2 * daily_vol)

# -------------------------
# 13. Output price ranges
# -------------------------
cat("\n---------------------------------\n")
cat("Implied BTC Price Range (Tomorrow)\n")
cat("---------------------------------\n")
cat("Last close price: $", round(last_price, 2), "\n\n")

cat("68% probability range:\n")
cat("Min: $", round(price_min_68, 2), "\n")
cat("Max: $", round(price_max_68, 2), "\n\n")

cat("95% probability range:\n")
cat("Min: $", round(price_min_95, 2), "\n")
cat("Max: $", round(price_max_95, 2), "\n")
cat("---------------------------------\n")



# -------------------------
# 14. VaR and Expected Shortfall (ES)
# -------------------------

alpha <- 0.05   # 95% confidence

# Degrees of freedom (Student-t)
df <- coef(fit)["shape"]

# Student-t quantile
q_alpha <- qt(alpha, df = df)

# ---------- VaR (return space) ----------
VaR_return <- q_alpha * daily_vol

# ---------- ES (return space) ----------
ES_return <- -daily_vol *
  (dt(q_alpha, df = df) / alpha) *
  ((df + q_alpha^2) / (df - 1))

# ---------- Convert to price losses ----------
VaR_price <- last_price * (1 - exp(VaR_return))
ES_price  <- last_price * (1 - exp(-ES_return))

# -------------------------
# 15. Output risk metrics
# -------------------------
cat("\n---------------------------------\n")
cat("One-Day Risk Metrics (BTC)\n")
cat("---------------------------------\n")
cat("Confidence level:", (1 - alpha) * 100, "%\n\n")

cat("Value at Risk (VaR):\n")
cat("Max loss not exceeded with 95% prob: $",
    round(VaR_price, 2), "\n\n")

cat("Expected Shortfall (ES):\n")
cat("Avg loss if VaR is breached: $",
    round(ES_price, 2), "\n")

cat("---------------------------------\n")


############################################################
# Fast Backtesting Threshold Breaches (Last 50 Days) - FIXED
############################################################

threshold_sigmas <- c(1, 1.5, 2)  # sigma levels
alpha_var <- 0.05                 # VaR 95%
N_days_to_test <- 100

end_index <- NROW(btc_returns) - 1
start_index <- max(1, end_index - N_days_to_test)

results <- data.frame(
  Date = index(btc_returns)[(start_index+1):end_index],
  Close = as.numeric(btc_prices[(start_index+1):end_index]),
  Breach_1sigma = 0,
  Breach_1.5sigma = 0,
  Breach_2sigma = 0,
  Breach_VaR = 0,
  Breach_ES = 0
)

# Loop over row indices of results
for (j in 1:N_days_to_test) {
  
  i <- start_index + j      # map to BTC index
  
  # Fit GJR-GARCH on data up to day i
  fit_fw <- ugarchfit(spec, btc_returns[1:i], solver = "hybrid")
  sigma_fw <- sigma(ugarchforecast(fit_fw, n.ahead = 1))
  df_fw <- coef(fit_fw)["shape"]
  
  P0 <- as.numeric(btc_prices[i])
  
  # Threshold prices
  thresholds_up <- P0 * exp(threshold_sigmas * sigma_fw)
  thresholds_down <- P0 * exp(-threshold_sigmas * sigma_fw)
  
  # Next day's close (or High/Low)
  next_close <- as.numeric(btc_prices[i+1])
  next_high <- next_close
  next_low <- next_close
  
  # Record breaches
  results$Breach_1sigma[j] <- ifelse(next_high > thresholds_up[1] | next_low < thresholds_down[1], 1, 0)
  results$Breach_1.5sigma[j] <- ifelse(next_high > thresholds_up[2] | next_low < thresholds_down[2], 1, 0)
  results$Breach_2sigma[j] <- ifelse(next_high > thresholds_up[3] | next_low < thresholds_down[3], 1, 0)
  
  # VaR 95% (downside)
  q_alpha <- qt(alpha_var, df = df_fw)
  VaR_return <- q_alpha * sigma_fw
  VaR_price <- P0 * (1 - exp(VaR_return))
  results$Breach_VaR[j] <- ifelse(next_low < VaR_price, 1, 0)
  
  # Expected Shortfall 95%
  ES_return <- -sigma_fw * (dt(q_alpha, df = df_fw)/alpha_var) * ((df_fw + q_alpha^2)/(df_fw - 1))
  ES_price <- P0 * (1 - exp(-ES_return))
  results$Breach_ES[j] <- ifelse(next_low < ES_price, 1, 0)
}

# -------------------------
# Summary statistics
# -------------------------
cat("\nThreshold Breach Summary (Last 100 Days)\n")
cat("----------------------------------------\n")
for (col in 3:7) {
  breaches <- sum(results[[col]])
  pct <- breaches / NROW(results) * 100
  cat(names(results)[col], ": ", breaches, " breaches (", round(pct,2), "%)\n", sep = "")
}

cat("\nLast 10 days of results:\n")
print(tail(results, 10))


############################################################
# High‑Volatility Period Backtest (October 2025)
############################################################

# Define the high‑vol period based on rough approximate dates
# (adjust if needed depending on your dataset range)
start_highvol <- as.Date("2025-09-15")
end_highvol   <- as.Date("2025-11-03")  # covers crash + follow‑through

# Find indices of btc_returns corresponding to those dates
dates_all <- index(btc_returns)
start_idx <- which(dates_all == start_highvol)
end_idx   <- which(dates_all == end_highvol)

# Cap to 50 days
if ((end_idx - start_idx + 1) > 50) {
  end_idx <- start_idx + 49
}

cat("Running high‑vol backtest from", dates_all[start_idx], "to", dates_all[end_idx], "\n")

# Initialize results
N_days <- end_idx - start_idx
results_highvol <- data.frame(
  Date = dates_all[(start_idx+1):(start_idx+N_days)],
  Close = as.numeric(btc_prices[(start_idx+1):(start_idx+N_days)]),
  Breach_1sigma = 0,
  Breach_1.5sigma = 0,
  Breach_2sigma = 0,
  Breach_VaR = 0,
  Breach_ES = 0
)

# Loop — same logic as before
for (j in 1:N_days) {
  i <- start_idx + j
  
  fit_fw <- ugarchfit(spec, btc_returns[1:i], solver = "hybrid")
  sigma_fw <- sigma(ugarchforecast(fit_fw, n.ahead = 1))
  df_fw <- coef(fit_fw)["shape"]
  
  P0 <- as.numeric(btc_prices[i])
  
  thresholds_up <- P0 * exp(threshold_sigmas * sigma_fw)
  thresholds_down <- P0 * exp(-threshold_sigmas * sigma_fw)
  
  next_close <- as.numeric(btc_prices[i+1])
  next_high <- next_close
  next_low <- next_close
  
  results_highvol$Breach_1sigma[j] <- ifelse(next_high > thresholds_up[1] | next_low < thresholds_down[1], 1, 0)
  results_highvol$Breach_1.5sigma[j] <- ifelse(next_high > thresholds_up[2] | next_low < thresholds_down[2], 1, 0)
  results_highvol$Breach_2sigma[j] <- ifelse(next_high > thresholds_up[3] | next_low < thresholds_down[3], 1, 0)
  
  q_alpha <- qt(alpha_var, df = df_fw)
  VaR_return <- q_alpha * sigma_fw
  VaR_price <- P0 * (1 - exp(VaR_return))
  results_highvol$Breach_VaR[j] <- ifelse(next_low < VaR_price, 1, 0)
  
  ES_return <- -sigma_fw * (dt(q_alpha, df = df_fw)/alpha_var) *
    ((df_fw + q_alpha^2)/(df_fw - 1))
  ES_price <- P0 * (1 - exp(-ES_return))
  results_highvol$Breach_ES[j] <- ifelse(next_low < ES_price, 1, 0)
}

# Summary
cat("\nThreshold Breach Summary (Oct 2025 High Vol)\n")
cat("-------------------------------------------\n")
for (col in 3:7) {
  breaches <- sum(results_highvol[[col]])
  pct <- breaches / NROW(results_highvol) * 100
  cat(names(results_highvol)[col], ": ", breaches,
      " breaches (", round(pct, 2), "%)\n", sep = "")
}

cat("\nHigh‑vol period dates:\n")
print(head(results_highvol$Date, 5))
print(tail(results_highvol$Date, 5))


############################################################
# Simple Strategy Simulation: "BTC will NOT surpass +1σ/+1.5σ"
############################################################

N_days <- 100
results_trade <- data.frame(
  Date = index(btc_returns)[(NROW(btc_returns)-N_days+1):NROW(btc_returns)-1],
  Close = as.numeric(btc_prices[(NROW(btc_prices)-N_days+1):NROW(btc_prices)-1]),
  Breach_1sigma = 0,
  Breach_1.5sigma = 0,
  Win_1sigma = 0,
  Win_1.5sigma = 0
)

# Strategy parameters
gain <- 0.0004  # 0.04%
loss <- -0.03   # -3%

cumulative_profit_1sigma <- 0
cumulative_profit_1.5sigma <- 0

for (j in 1:N_days) {
  i <- NROW(btc_returns) - N_days + j
  
  # Fit GJR-GARCH on all data up to day i
  fit_fw <- ugarchfit(spec, btc_returns[1:i], solver = "hybrid")
  sigma_fw <- sigma(ugarchforecast(fit_fw, n.ahead = 1))
  
  P0 <- as.numeric(btc_prices[i])
  
  # Threshold prices for +1σ and +1.5σ
  threshold_1sigma <- P0 * exp(sigma_fw)
  threshold_1.5sigma <- P0 * exp(1.5 * sigma_fw)
  
  next_close <- as.numeric(btc_prices[i+1])
  
  # Did the price breach the threshold upwards?
  breach_1sigma <- next_close > threshold_1sigma
  breach_1.5sigma <- next_close > threshold_1.5sigma
  
  results_trade$Breach_1sigma[j] <- breach_1sigma
  results_trade$Breach_1.5sigma[j] <- breach_1.5sigma
  
  # Calculate wins/losses
  win_1sigma <- ifelse(!breach_1sigma, gain, loss)
  win_1.5sigma <- ifelse(!breach_1.5sigma, gain, loss)
  
  cumulative_profit_1sigma <- cumulative_profit_1sigma + win_1sigma
  cumulative_profit_1.5sigma <- cumulative_profit_1.5sigma + win_1.5sigma
  
  results_trade$Win_1sigma[j] <- win_1sigma
  results_trade$Win_1.5sigma[j] <- win_1.5sigma
}

# Results summary
cat("\nStrategy Results Over Last 100 Days\n")
cat("-----------------------------------\n")
cat("Bet on +1σ: Total Profit/Loss =", round(cumulative_profit_1sigma*100, 2), "%\n")
cat("Bet on +1.5σ: Total Profit/Loss =", round(cumulative_profit_1.5sigma*100, 2), "%\n")

# Optional: % wins
pct_wins_1sigma <- mean(!results_trade$Breach_1sigma) * 100
pct_wins_1.5sigma <- mean(!results_trade$Breach_1.5sigma) * 100

cat("Bet on +1σ: % Wins =", round(pct_wins_1sigma,2), "%\n")
cat("Bet on +1.5σ: % Wins =", round(pct_wins_1.5sigma,2), "%\n")

# Inspect last 10 days
cat("\nLast 10 days of strategy outcomes:\n")
print(tail(results_trade, 10))

