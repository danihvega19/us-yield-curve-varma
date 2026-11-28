# ==============================================================================
# U.S. TREASURY YIELD CURVE MODELING (FRED)
# ==============================================================================

library(quantmod)
library(xts)
library(MTS)
library(lmtest)
library(sandwich)

# 1. DATA RETRIEVAL AND PREPROCESSING
yield_tickers <- c("TB3MS", "DGS2", "DGS10")

getSymbols(yield_tickers, src = "FRED", from = "2010-01-01", to = "2026-08-01")

yield_curve <- merge(TB3MS, DGS2, DGS10)
monthly_curve <- to.monthly(yield_curve, OHLC = FALSE)
colnames(monthly_curve) <- c("Yield_3M", "Yield_2Y", "Yield_10Y")
monthly_curve <- na.omit(monthly_curve)

# Stationarity transformation: First differences
diff_curve <- diff(monthly_curve)
diff_curve <- na.omit(diff_curve)

# 2. TRAIN / TEST SPLIT
T_total <- nrow(diff_curve)
T_train <- T_total - 3

train_data <- diff_curve[1:T_train, ]
test_data  <- diff_curve[(T_train + 1):T_total, ]

Z_train <- as.matrix(train_data)
Z_test  <- as.matrix(test_data)

# 3. INTERCEPT SIGNIFICANCE TESTS (HAC / NEWEY-WEST)
fit_3M  <- lm(Z_train[, "Yield_3M"] ~ 1)
coeftest(fit_3M, vcov = vcovHAC(fit_3M))

fit_2Y  <- lm(Z_train[, "Yield_2Y"] ~ 1)
coeftest(fit_2Y, vcov = vcovHAC(fit_2Y))

fit_10Y <- lm(Z_train[, "Yield_10Y"] ~ 1)
coeftest(fit_10Y, vcov = vcovHAC(fit_10Y))

# 4. ORDER IDENTIFICATION USING ECCM MATRIX
Eccm(Z_train, maxp = 3, maxq = 3)

# 5. VARMA(1,1) MODEL ESTIMATION WITHOUT INTERCEPT
fit_varma <- VARMA(Z_train, p = 1, q = 1, include.mean = FALSE)

# 6. RESIDUAL DIAGNOSTICS (MULTIVARIATE LJUNG-BOX & ZERO-MEAN TESTS)
residuals_varma <- fit_varma$residuals

mq(residuals_varma, lag = 12)

t.test(residuals_varma[, 1])
t.test(residuals_varma[, 2])
t.test(residuals_varma[, 3])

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