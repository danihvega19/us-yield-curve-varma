# Multivariate Modeling of the US Yield Curve using a VARMA(1,1) Model

This repository contains the empirical and econometric implementation of my Bachelor's Thesis (*Trabajo de Fin de Grado*), focusing on the joint analysis and forecasting of the US Treasury term structure of interest rates using a Vector Autoregressive Moving Average **VARMA(1,1)** model.

## 📋 Executive Summary

The yield curve reflects market expectations regarding economic growth, inflation, and monetary policy. Because different maturity segments respond interdependently to macroeconomic shocks, a univariate approach overlooks cross-sectional dynamics across tenors.

In this project, the monthly evolution of three key nodes of the US yield curve (**3-month, 2-year, and 10-year**) is modeled jointly:

* **Methodological Approach:** First differences are applied to ensure stationarity, the significance of intercept terms is tested via HAC-robust estimators (Newey-West), optimal lag orders are identified using the Extended Cross-Correlation Matrix (**ECCM**), and a zero-mean **VARMA(1,1)** model is estimated.
* **Validation:** An out-of-sample test set is held out to evaluate point forecasting accuracy and 95% confidence intervals over an $h = 3$ month horizon.

## 📊 Data and Variables

Data are retrieved directly from the Federal Reserve Economic Data (**FRED**) database via the `quantmod` package, covering the sample period starting in **January 2010** at a monthly frequency (end-of-month):

| FRED Series | Model Variable | Description | Curve Segment |
| :--- | :--- | :--- | :--- |
| `TB3MS` | `Bono3M` | 3-Month Treasury Bill Secondary Market Rate | Short-end |
| `DGS2` | `Bono2A` | 2-Year Treasury Constant Maturity Rate | Belly / Medium-term |
| `DGS10` | `Bono10A` | 10-Year Treasury Constant Maturity Rate | Long-end |

To operate within a stationary framework, estimation is performed on **monthly first differences** ($\Delta y_t = y_t - y_{t-1}$), representing monthly yield changes in percentage points.

## ⚙️ Econometric Methodology

The R workflow follows a rigorous multivariate time series modeling pipeline:

1. **Preprocessing & Stationarity:** Homogeneous monthly aggregation, missing value handling (`na.omit`), and first-order differencing.
2. **Chronological Train/Test Split:** Time-ordered partitioning, reserving the last $h = 3$ observations as the out-of-sample test set to prevent data leakage.
3. **Intercept Significance Testing (HAC):** Individual testing of drift/mean terms on differenced series using Heteroskedasticity and Autocorrelation Consistent (**Newey-West**) standard errors, justifying a zero-mean specification (`include.mean = FALSE`).
4. **Order Identification (ECCM):** Computation of the *Extended Cross-Correlation Matrix* (`Eccm`) up to maximum orders $p_{\max}=3, q_{\max}=3$ to identify a parsimonious $\text{VARMA}(1,1)$ structure.
5. **Multivariate Estimation:** Joint estimation of the $\text{VARMA}(1,1)$ system via conditional/exact maximum likelihood (`MTS::VARMA`).
6. **Residual Diagnostics:**
   * Multivariate Ljung-Box portmanteau test (`mq`, up to 12 lags) to verify the absence of serial autocorrelation in the residuals.
   * Univariate $t$-tests to confirm zero-mean innovations.
7. **Forecasting & Confidence Intervals:** Multi-step ahead forecasting for $h = 1, 2, 3$ months with **95% confidence bands** ($\hat{y}_{T+h|T} \pm 1.96 \cdot \hat{\sigma}_{T+h|T}$) and direct comparison against actual out-of-sample realizations.

## 🗂️ Repository Structure

```text
├── README.md                              # Main project documentation
├── Modelización_Curva_de_Tipos_EEUU.R     # End-to-end R script (data, estimation, diagnostics & forecast)
├── figures/                               # (Optional) Time series, residual diagnostics, and forecast plots
└── docs/                                  # (Optional) Full undergraduate thesis document (in Spanish)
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
   git clone https://github.com/your-username/us-yield-curve-varma.git
   cd us-yield-curve-varma
   ```

2. Run the main script in RStudio or from your terminal:
   ```r
   source("Modelización_Curva_de_Tipos_EEUU.R")
   ```
   > *Note:* The script fetches live data directly from the public FRED API, so an active internet connection is required.

## 💡 Limitations & Future Extensions

* **Volatility Dynamics:** Interest rates exhibit volatility clustering across monetary policy regimes. A natural extension is coupling a multivariate **VARMA-GARCH (BEKK or DCC)** specification to the model residuals.
* **Long-Run Equilibrium:** If the series in levels exhibit cointegration, a Vector Error Correction Model (**VECM**) could be evaluated against the first-differenced specification.
* **Rolling-Window Validation:** Expanding the out-of-sample evaluation via a rolling or expanding window backtest to compute aggregate error metrics (RMSE, MAE) across multiple monetary policy cycles.

## 👤 Author

**[Your Full Name]**
* [LinkedIn](https://www.linkedin.com/in/your-profile)
* [GitHub](https://github.com/your-username)