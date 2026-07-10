###############################################################################
# DCC-GARCH Model with GPR as Exogenous Variable
# Paper: "The Gold Market as a Safe Haven Against Stock Market Uncertainty"
###############################################################################

# ── 0. Packages ──────────────────────────────────────────────────────────────
pkgs <- c("rugarch", "rmgarch", "vars", "ggplot2", "xts", "moments")
new <- pkgs[!(pkgs %in% installed.packages()[,"Package"])]
if (length(new)) install.packages(new)

library(rugarch)
library(rmgarch)
library(vars)
library(ggplot2)
library(xts)
library(moments)

# ── 1. Read & Prepare Data ──────────────────────────────────────────────────
data <- read.csv("returns.csv", check.names = FALSE)
data$Date <- as.Date(data$Date)
colnames(data) <- c("Date", "SP500", "GOLD", "GPR")
data <- na.omit(data)
n <- nrow(data)

cat("=== DATA SUMMARY ===\n")
cat("Sample:", as.character(data$Date[1]), "to", as.character(data$Date[n]), "\n")
cat("Obs:", n, "\n\n")

# ── 2. Descriptive Statistics ────────────────────────────────────────────────
desc <- data.frame(
  Mean     = sapply(data[,2:4], mean),
  SD       = sapply(data[,2:4], sd),
  Min      = sapply(data[,2:4], min),
  Max      = sapply(data[,2:4], max),
  Skewness = sapply(data[,2:4], skewness),
  Kurtosis = sapply(data[,2:4], kurtosis)
)
cat("=== DESCRIPTIVE STATISTICS ===\n")
print(round(desc, 4))
cat("\n")

# ── 3. VAR Lag Selection (AIC) ──────────────────────────────────────────────
y <- cbind(data$GOLD, data$SP500)
colnames(y) <- c("GOLD", "SP500")

var_sel <- VARselect(y, lag.max = 8, type = "const",
                     exogen = matrix(data$GPR, ncol = 1, dimnames = list(NULL, "GPR")))
cat("=== VAR LAG SELECTION ===\n")
print(var_sel$selection)
p <- as.integer(var_sel$selection["AIC(n)"])
cat("Selected lag (AIC): p =", p, "\n\n")

# ── 4. Build Regressors ─────────────────────────────────────────────────────
idx <- (p + 1):n

gold_t  <- data$GOLD[idx]
sp500_t <- data$SP500[idx]
gpr_t   <- data$GPR[idx]
dates_t <- data$Date[idx]

# VAR lag matrix (both variables, p lags each)
lag_mat <- matrix(NA, nrow = length(idx), ncol = 2 * p)
cnames  <- character(2 * p)
for (i in 1:p) {
  lag_mat[, 2*(i-1) + 1] <- data$GOLD[idx - i]
  lag_mat[, 2*(i-1) + 2] <- data$SP500[idx - i]
  cnames[2*(i-1) + 1]    <- paste0("GOLD_L", i)
  cnames[2*(i-1) + 2]    <- paste0("SP500_L", i)
}
colnames(lag_mat) <- cnames

# Mean equation regressors: VAR lags + GPR
ext_mean <- cbind(lag_mat, GPR = gpr_t)

# Variance equation regressors: GPR
ext_var <- matrix(gpr_t, ncol = 1, dimnames = list(NULL, "GPR"))

# ── 5. MODEL 1: DCC-GARCH with contemporaneous GPR_t ────────────────────────
cat("=== ESTIMATING MODEL 1: DCC-GARCH with GPR_t ===\n\n")

spec1 <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,1),
                        external.regressors = ext_var),
  mean.model = list(armaOrder = c(0,0), include.mean = TRUE,
                    external.regressors = ext_mean),
  distribution.model = "ged"
)

mspec1    <- multispec(replicate(2, spec1))
dcc_spec1 <- dccspec(uspec = mspec1, dccOrder = c(1,1),
                     distribution = "mvnorm")

ret1 <- cbind(gold_t, sp500_t)
colnames(ret1) <- c("GOLD", "SP500")

dcc_fit1 <- dccfit(dcc_spec1, data = ret1)

cat("\n=== MODEL 1 RESULTS ===\n")
print(dcc_fit1)

# ── 6. MODEL 2 (Robustness): DCC-GARCH with lagged GPR_{t-1} ───────────────
cat("\n=== ESTIMATING MODEL 2: DCC-GARCH with GPR_{t-1} (Robustness) ===\n\n")

gpr_lag <- data$GPR[idx - 1]

ext_mean2 <- cbind(lag_mat, GPR_L1 = gpr_lag)
ext_var2  <- matrix(gpr_lag, ncol = 1, dimnames = list(NULL, "GPR_L1"))

spec2 <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,1),
                        external.regressors = ext_var2),
  mean.model = list(armaOrder = c(0,0), include.mean = TRUE,
                    external.regressors = ext_mean2),
  distribution.model = "ged"
)

mspec2    <- multispec(replicate(2, spec2))
dcc_spec2 <- dccspec(uspec = mspec2, dccOrder = c(1,1),
                     distribution = "mvnorm")

dcc_fit2 <- dccfit(dcc_spec2, data = ret1)

cat("\n=== MODEL 2 RESULTS ===\n")
print(dcc_fit2)

# ── 7. Extract & Plot Dynamic Conditional Correlations ───────────────────────

# --- Model 1 ---
rho1 <- rcor(dcc_fit1)[1, 2, ]
rho_xts1 <- xts(rho1, order.by = dates_t)

png("dcc_correlation_model1.png", width = 900, height = 450, res = 120)
plot(rho_xts1, main = "Dynamic Conditional Correlation: Gold & S&P 500 (GPR_t)",
     ylab = "Correlation", col = "steelblue", lwd = 1.5)
abline(h = mean(rho1), col = "red", lty = 2, lwd = 1.2)
legend("topright", legend = paste("Mean =", round(mean(rho1), 4)),
       col = "red", lty = 2, cex = 0.8)
dev.off()

# --- Model 2 ---
rho2 <- rcor(dcc_fit2)[1, 2, ]
rho_xts2 <- xts(rho2, order.by = dates_t)

png("dcc_correlation_model2.png", width = 900, height = 450, res = 120)
plot(rho_xts2, main = "Dynamic Conditional Correlation: Gold & S&P 500 (GPR_{t-1})",
     ylab = "Correlation", col = "darkorange", lwd = 1.5)
abline(h = mean(rho2), col = "red", lty = 2, lwd = 1.2)
legend("topright", legend = paste("Mean =", round(mean(rho2), 4)),
       col = "red", lty = 2, cex = 0.8)
dev.off()

# ── 8. Conditional Variances ────────────────────────────────────────────────
cov1 <- rcov(dcc_fit1)
h11  <- cov1[1, 1, ]   # Gold conditional variance
h22  <- cov1[2, 2, ]   # SP500 conditional variance

png("conditional_variances.png", width = 900, height = 600, res = 120)
par(mfrow = c(2, 1), mar = c(4, 4, 3, 1))
plot(dates_t, h11, type = "l", col = "goldenrod", lwd = 1.3,
     main = "Conditional Variance – Gold", xlab = "", ylab = "Variance")
plot(dates_t, h22, type = "l", col = "darkblue", lwd = 1.3,
     main = "Conditional Variance – S&P 500", xlab = "Date", ylab = "Variance")
par(mfrow = c(1, 1))
dev.off()

# ── 9. Optimal Hedge Ratio ──────────────────────────────────────────────────
h12 <- cov1[1, 2, ]
hedge <- h12 / h22   # beta_t = Cov(gold,sp) / Var(sp)

png("hedge_ratio.png", width = 900, height = 400, res = 120)
plot(dates_t, hedge, type = "l", col = "darkgreen", lwd = 1.3,
     main = "Time-Varying Optimal Hedge Ratio (Gold / S&P 500)",
     xlab = "Date", ylab = "Hedge Ratio")
abline(h = mean(hedge), col = "red", lty = 2, lwd = 1.2)
legend("topright", paste("Mean =", round(mean(hedge), 4)),
       col = "red", lty = 2, cex = 0.8)
dev.off()

# ── 10. Safe-Haven Analysis ─────────────────────────────────────────────────
# Check correlation during high GPR periods (top quartile)
gpr_q75 <- quantile(gpr_t, 0.75)
high_gpr <- gpr_t >= gpr_q75
low_gpr  <- gpr_t <  gpr_q75

cat("\n=== SAFE-HAVEN ANALYSIS ===\n")
cat("Mean DCC (full sample)          :", round(mean(rho1), 4), "\n")
cat("Mean DCC (high GPR, top 25%)    :", round(mean(rho1[high_gpr]), 4), "\n")
cat("Mean DCC (low GPR, bottom 75%)  :", round(mean(rho1[low_gpr]), 4), "\n")
cat("If correlation is negative during high GPR => gold acts as safe haven.\n\n")

# ── 11. Summary Table for Presentation ──────────────────────────────────────
cat("=== PARAMETER ESTIMATES: MODEL 1 (GPR_t) ===\n")
print(coef(dcc_fit1))
cat("\n=== PARAMETER ESTIMATES: MODEL 2 (GPR_{t-1}) ===\n")
print(coef(dcc_fit2))

cat("\n=== LOG-LIKELIHOOD ===\n")
cat("Model 1 (GPR_t)  :", likelihood(dcc_fit1), "\n")
cat("Model 2 (GPR_t-1):", likelihood(dcc_fit2), "\n")

cat("\n=== INFO CRITERIA (Model 1) ===\n")
print(infocriteria(dcc_fit1))

cat("\nAll plots saved to working directory.\n")
cat("Done!\n")
