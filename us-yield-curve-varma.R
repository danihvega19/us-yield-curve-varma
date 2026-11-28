# ==============================================================================
# U.S. TREASURY YIELD CURVE MODELING (FRED)
# ==============================================================================

library(quantmod)
library(xts)
library(MTS)
library(lmtest)
library(sandwich)

set.seed(123)
save_outputs <- FALSE # Set to TRUE to export result tables to outputs/

# 1. DATA RETRIEVAL AND PREPROCESSING
yield_tickers <- c("TB3MS", "DGS2", "DGS10")

# Fixed sample window (2010-01-01 to 2026-08-01) preserved for exact study reproducibility
getSymbols(yield_tickers, src = "FRED", from = "2010-01-01", to = "2026-08-01")

yield_curve <- merge(TB3MS, DGS2, DGS10)
monthly_curve <- to.monthly(yield_curve, OHLC = FALSE)
colnames(monthly_curve) <- c("Yield_3M", "Yield_2Y", "Yield_10Y")

# Stationarity transformation: First differences
diff_curve <- diff(monthly_curve)

# Keep only complete observations (no NAs across any series)
rows_before <- nrow(diff_curve)
diff_curve <- diff_curve[complete.cases(diff_curve), ]
rows_after <- nrow(diff_curve)

cat("Rows removed due to NAs:", rows_before - rows_after, "\n")

# 2. TRAIN / TEST SPLIT
T_total <- nrow(diff_curve)
T_train <- T_total - 3

train_data <- diff_curve[1:T_train, ]
test_data  <- diff_curve[(T_train + 1):T_total, ]

Z_train <- as.matrix(train_data)
Z_test  <- as.matrix(test_data)

# 3. INTERCEPT SIGNIFICANCE TESTS (HAC / NEWEY-WEST)
hac_tests <- lapply(colnames(Z_train), function(col_name) {
  fit_mean <- lm(Z_train[, col_name] ~ 1)
  coeftest(fit_mean, vcov = vcovHAC(fit_mean))
})
names(hac_tests) <- colnames(Z_train)
print(hac_tests)

# 4. ORDER IDENTIFICATION USING ECCM MATRIX
Eccm(Z_train, maxp = 3, maxq = 3)

# 5. VARMA(1,1) MODEL ESTIMATION WITHOUT INTERCEPT
fit_varma <- VARMA(Z_train, p = 1, q = 1, include.mean = FALSE)

# 6. RESIDUAL DIAGNOSTICS (MULTIVARIATE LJUNG-BOX, ARCH CHECK & ZERO-MEAN TESTS)
residuals_varma <- fit_varma$residuals

cat("\n--- Multivariate Ljung-Box Test on Residuals (lag = 12) ---\n")
mq(residuals_varma, lag = 12)

cat("\n--- Multivariate Ljung-Box Test on Squared Residuals (ARCH check, lag = 12) ---\n")
mq(residuals_varma^2, lag = 12)

cat("\n--- Estimated Innovation Covariance Matrix (Sigma) ---\n")
print(round(fit_varma$Sigma, 6))

cat("\n--- Zero-Mean t-Tests on Residuals ---\n")
residual_t_tests <- lapply(seq_len(ncol(residuals_varma)), function(j) {
  t.test(residuals_varma[, j])
})
names(residual_t_tests) <- colnames(Z_train)
print(residual_t_tests)

# 7. OUT-OF-SAMPLE FORECASTING (h = 3 MONTHS AHEAD)
pred_varma <- VARMApred(fit_varma, h = 3)

point_forecast <- pred_varma$pred
forecast_se    <- pred_varma$se

z_crit <- qnorm(0.975) # 95% confidence level

ci_lower <- point_forecast - z_crit * forecast_se
ci_upper <- point_forecast + z_crit * forecast_se

var_names <- c("Yield_3M", "Yield_2Y", "Yield_10Y")

# ==============================================================================
# FORMATTED FORECAST OUTPUT
# ==============================================================================

cat("\n=========================================================\n")
cat("       FORECASTS AND 95% CONFIDENCE INTERVALS           \n")
cat("=========================================================\n\n")

for (h in 1:3) {
  cat(paste0("--- HORIZON h = ", h, " MONTH(S) AHEAD ---\n"))
  
  table_h <- data.frame(
    "Lower_Bound"    = ci_lower[h, ],
    "Point_Forecast" = point_forecast[h, ],
    "Upper_Bound"    = ci_upper[h, ],
    "Std_Error"      = forecast_se[h, ],
    row.names = var_names
  )
  
  print(round(table_h, 4))
  cat("\n")
}

# 8. OUT-OF-SAMPLE FORECAST EVALUATION (TEST SET)
evaluation_table <- data.frame(
  Maturity      = colnames(diff_curve),
  Actual_t1     = round(Z_test[1, ], 4),
  Forecast_t1   = round(point_forecast[1, ], 4),
  Actual_t2     = round(Z_test[2, ], 4),
  Forecast_t2   = round(point_forecast[2, ], 4),
  Actual_t3     = round(Z_test[3, ], 4),
  Forecast_t3   = round(point_forecast[3, ], 4)
)

print(evaluation_table, row.names = FALSE)

# Forecast errors: Actual - Point Forecast (rows = horizons h=1..3, cols = maturities)
forecast_errors <- Z_test - point_forecast

# Summary metrics per maturity across the test horizon
rmse_by_maturity <- sqrt(colMeans(forecast_errors^2, na.rm = TRUE))
mae_by_maturity  <- colMeans(abs(forecast_errors), na.rm = TRUE)

# Check whether actual values fall inside the 95% confidence interval
inside_ci <- (Z_test >= ci_lower) & (Z_test <= ci_upper)
ci_hits_by_maturity <- colSums(inside_ci, na.rm = TRUE)

cat("\n--- Forecast Errors Matrix (Actual - Point Forecast, h = 1..3) ---\n")
print(round(forecast_errors, 4))

metrics_table <- data.frame(
  Maturity   = colnames(Z_test),
  RMSE       = round(rmse_by_maturity, 4),
  MAE        = round(mae_by_maturity, 4),
  CI_95_Hits = paste0(ci_hits_by_maturity, "/", nrow(Z_test))
)

cat("\n=========================================================\n")
cat("      OUT-OF-SAMPLE ERROR METRICS BY MATURITY            \n")
cat("=========================================================\n\n")
print(metrics_table, row.names = FALSE)

# Benchmark: Zero-change forecast in first differences (Random Walk in levels)
benchmark_forecast <- matrix(0, nrow = nrow(Z_test), ncol = ncol(Z_test))
colnames(benchmark_forecast) <- colnames(Z_test)

benchmark_errors <- Z_test - benchmark_forecast
rmse_benchmark   <- sqrt(colMeans(benchmark_errors^2, na.rm = TRUE))
mae_benchmark    <- colMeans(abs(benchmark_errors), na.rm = TRUE)

comparison_table <- data.frame(
  Maturity       = colnames(Z_test),
  RMSE_VARMA     = round(rmse_by_maturity, 4),
  RMSE_Benchmark = round(rmse_benchmark, 4),
  MAE_VARMA      = round(mae_by_maturity, 4),
  MAE_Benchmark  = round(mae_benchmark, 4),
  Better_RMSE    = rmse_by_maturity < rmse_benchmark
)

cat("\n=========================================================\n")
cat("       VARMA(1,1) VS. ZERO-CHANGE BENCHMARK             \n")
cat("=========================================================\n\n")
print(comparison_table, row.names = FALSE)

# Optional toggle at top of script: save_outputs <- FALSE

# Build consolidated tidy table across horizons h = 1..3 and maturities
var_names <- colnames(Z_test)
n_h <- nrow(Z_test)
n_k <- ncol(Z_test)

detailed_results <- do.call(rbind, lapply(seq_len(n_h), function(h) {
  data.frame(
    Horizon       = rep(h, n_k),
    Maturity      = var_names,
    Actual        = as.numeric(Z_test[h, ]),
    Forecast      = as.numeric(point_forecast[h, ]),
    Error         = as.numeric(forecast_errors[h, ]),
    Lower_95      = as.numeric(ci_lower[h, ]),
    Upper_95      = as.numeric(ci_upper[h, ]),
    In_CI_95      = as.numeric(inside_ci[h, ]),
    stringsAsFactors = FALSE
  )
}))

# Round only for clean console display
detailed_display <- detailed_results
num_cols <- c("Actual", "Forecast", "Error", "Lower_95", "Upper_95")
detailed_display[num_cols] <- lapply(detailed_display[num_cols], round, 4)

cat("\n=========================================================\n")
cat("       CONSOLIDATED OUT-OF-SAMPLE RESULTS (h = 1..3)    \n")
cat("=========================================================\n\n")
print(detailed_display, row.names = FALSE)

# Optional export to outputs/ without touching root directory by default
if (isTRUE(save_outputs)) {
  dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
  write.csv2(detailed_results, "outputs/varma11_forecast_details.csv", row.names = FALSE)
  write.csv2(comparison_table, "outputs/varma11_benchmark_comparison.csv", row.names = FALSE)
}
