# Multivariate Modeling of the US Yield Curve using a VARMA(1,1) Model

This repository contains the empirical and econometric implementation of my Bachelor's Thesis (*Trabajo de Fin de Grado*), focusing on the joint analysis and forecasting of the US Treasury term structure of interest rates using a Vector Autoregressive Moving Average **VARMA(1,1)** model.

## 📋 Executive Summary

The yield curve reflects market expectations regarding economic growth, inflation, and monetary policy. Because different maturity segments respond interdependently to macroeconomic shocks, a univariate approach overlooks cross-sectional dynamics across tenors.

In this project, the monthly evolution of three key nodes of the US yield curve (**3-month, 2-year, and 10-year**) is modeled jointly:

* **Methodological Approach:** First differences are applied to ensure stationarity, the significance of intercept terms is tested via HAC-robust estimators (Newey-West), optimal lag orders are identified using the Extended Cross-Correlation Matrix (**ECCM**), and a zero-mean **VARMA(1,1)** model is estimated.
* **Validation:** An out-of-sample test set is held out to evaluate point forecasting accuracy (`RMSE`, `MAE`), 95% confidence interval coverage, and performance against a zero-change benchmark over an $h = 3$ month horizon.

## 📊 Data and Variables

Data are retrieved directly from the Federal Reserve Economic Data (**FRED**) database via the `quantmod` package, over a fixed sample window (**January 2010 to August 2026**, end-of-month frequency) preserved for exact reproducibility of the study results:

| FRED Series | Model Variable | Description | Curve Segment |
| :--- | :--- | :--- | :--- |
| `TB3MS` | `Yield_3M` | 3-Month Treasury Bill Secondary Market Rate | Short-end |
| `DGS2` | `Yield_2Y` | 2-Year Treasury Constant Maturity Rate | Belly / Medium-term |
| `DGS10` | `Yield_10Y` | 10-Year Treasury Constant Maturity Rate | Long-end |

![U.S. Treasury Yield Curve Nodes in Levels](figures/01_yield_curve_levels.png)

To operate within a stationary framework, estimation is performed on **monthly first differences** ($\Delta y_t = y_t - y_{t-1}$), representing monthly yield changes in percentage points.

![Stationary Monthly Yield Changes](figures/02_yield_curve_diff.png)

## ⚙️ Econometric Methodology

The R workflow follows a modular multivariate time series modeling pipeline:

1. **Preprocessing & Stationarity:** Homogeneous monthly aggregation, first-order differencing, and explicit filtering of incomplete rows via `complete.cases()`.
2. **Chronological Train/Test Split:** Time-ordered partitioning, reserving the last $h = 3$ observations as the out-of-sample test set to prevent data leakage.
3. **Intercept Significance Testing (HAC):** Individual testing of drift/mean terms on differenced series using Heteroskedasticity and Autocorrelation Consistent (**Newey-West**) standard errors (`vcovHAC`), justifying a zero-mean specification (`include.mean = FALSE`).
4. **Order Identification (ECCM):** Computation of the *Extended Cross-Correlation Matrix* (`Eccm`) up to maximum orders $p_{\max}=3, q_{\max}=3$ to identify a parsimonious $\text{VARMA}(1,1)$ structure.
5. **Multivariate Estimation:** Joint estimation of the $\text{VARMA}(1,1)$ system via conditional/exact maximum likelihood (`MTS::VARMA`).
6. **Residual Diagnostics:**
   * Multivariate Ljung-Box portmanteau test (`mq`, up to 12 lags) to verify the absence of serial autocorrelation in the residuals.
   * Zero-mean $t$-tests across all series residuals to confirm unbiased innovations.

![VARMA(1,1) Residual Diagnostics](figures/03_residual_diagnostics.png)

7. **Forecasting, Evaluation & Benchmark Comparison:** Multi-step ahead forecasting for $h = 1, 2, 3$ months with **95% confidence bands** ($`\hat{y}_{T+h\vert{}T} \pm 1.96 \cdot \hat{\sigma}_{T+h\vert{}T}`$), out-of-sample error metrics (`RMSE`, `MAE`, and 95% CI hit counts), and comparison against a zero-change benchmark in first differences (equivalent to a random walk in levels).

## 📈 Out-of-Sample Evaluation ($h = 3$ Months)

Comparing the $\text{VARMA}(1,1)$ model against a zero-change benchmark ($\hat{y}_{T+h\vert{}T} = 0$ in first differences) across the 3-month test window yields:

| Maturity | `RMSE_VARMA` | `RMSE_Benchmark` | `MAE_VARMA` | `MAE_Benchmark` | Beats Benchmark (`RMSE`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Yield_3M` | `0.0380` | `0.0535` | `0.0367` | `0.0467` | **Yes** |
| `Yield_2Y` | `0.1363` | `0.1268` | `0.1302` | `0.1200` | No |
| `Yield_10Y` | `0.0762` | `0.0580` | `0.0692` | `0.0500` | No |

* **Short-end (`Yield_3M`):** The $\text{VARMA}(1,1)$ outperforms the zero-change benchmark in both `RMSE` (`0.0380` vs. `0.0535`) and `MAE` (`0.0367` vs. `0.0467`), capturing short-term dynamics more effectively than a no-change rule.
* **Medium- and long-end (`Yield_2Y`, `Yield_10Y`):** The naive zero-change benchmark remains competitive over this short 3-month window, reflecting the higher sensitivity of intermediate and long maturities to shifting rate expectations and macroeconomic surprises.

![Out-of-Sample Forecast Evaluation](figures/04_out_of_sample_forecast.png)

## 🗂️ Repository Structure

```text
├── README.md                  # Main project documentation
├── us-yield-curve-varma.R     # End-to-end R script (data, estimation, diagnostics, forecast & evaluation)
└── figures/                   # Time series, residual diagnostics, and forecast plots
```

## 🚀 Getting Started

### Prerequisites

You need **R** ($\ge 4.0$) installed along with the following CRAN packages:

```r
install.packages(c("quantmod", "xts", "MTS", "lmtest", "sandwich"))
```

### Running the Analysis

1. Clone this repository to your local machine:
   ```bash
   git clone https://github.com/danihvega19/us-yield-curve-varma.git
   cd us-yield-curve-varma
   ```

2. Run the main script in RStudio or from your terminal:
   ```r
   source("us-yield-curve-varma.R")
   ```
   > *Note:* The script fetches live data directly from the public FRED API, so an active internet connection is required.

## 💡 Limitations & Future Extensions

* **Volatility Dynamics:** Interest rates exhibit volatility clustering across monetary policy regimes. A natural extension is coupling a multivariate **VARMA-GARCH (BEKK or DCC)** specification to the model residuals.
* **Long-Run Equilibrium:** If the series in levels exhibit cointegration, a Vector Error Correction Model (**VECM**) could be evaluated against the first-differenced specification.
* **Rolling-Window Validation:** Expanding the out-of-sample evaluation via a rolling or expanding window backtest to compute aggregate error metrics (RMSE, MAE) across multiple monetary policy cycles.

## 👤 Author

**Daniel Hernández Vega**
* [LinkedIn](https://www.linkedin.com/in/daniel-hernandez-vega-624773386)
* [GitHub](https://github.com/danihvega19)
