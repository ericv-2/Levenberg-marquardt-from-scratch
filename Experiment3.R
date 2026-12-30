###Eric Vargas Riera: Experiment 3

#Implement the gain-ratio rule for lambda and apply it to real data: the daily
#volatility of Bitcoin, measured by the absolute value of its daily returns.
#Fit the exponential decay m(x; beta) = beta1 * exp(-beta2 * x) to the
#autocorrelation of the volatility at lags x = 1, ..., 60 days, to estimate how
#quickly a volatile period is forgotten. Plot the fit and the sequences of
#lambda and S. Explore two corner cases: an over-parametrized model (a sum of
#two exponentials with similar rates) and noisy data.


#setwd("../../../../Users/ericv/Desktop/Matematicas/Project/")

library(data.table)

##Processing data: CLAUDE CODE MADE THIS STEP

#The original file has one price per minute and is too large to include, so it
#was reduced once to one closing price per day with this code:
#
#library(data.table)
#d = fread("btcusd_1-min_data.csv", skip = 4000000, header = FALSE,
#          select = c(1, 5), col.names = c("Timestamp", "Close"))
#d = d[!is.na(Close) & Timestamp >= 1577836800]
#d[, date := as.Date(as.POSIXct(Timestamp, origin = "1970-01-01", tz = "UTC"))]
#daily = d[, .(close = Close[.N]), by = date]
#write.csv(daily, "btc_daily.csv", row.names = FALSE)

daily = read.csv("btc_daily.csv")


##Starting with some parameters

daily_return = c()

for (n in 2:nrow(daily)){
  daily_return[n-1] = log(daily$close[n]/daily$close[n-1])
  
}

volatility = abs(daily_return)

x = 1:60
y = acf(volatility, lag.max = 60, plot = FALSE)$acf[-1]


plot(x,y)


##Setting up LM with gain ratio

#models
model_e1 = function(b, x){
  b[1] * exp(-b[2]*x)
}

jacobian1 = function(b, x){
  column_1 = exp(-b[2]*x)
  column_2 = -x*b[1]*exp(-b[2]*x)
  cbind(column_1, column_2)
}

res1 = function(b, x, y){
  y - model_e1(b, x)
}

S1 = function(b, x, y){
  sum(res1(b, x, y)^2)
}

iteration_ex1 = function(beta, lambda, n_iterations){ 
  for (i in 0:n_iterations){
    J = jacobian1(beta, x)
    r = res1(beta, x, y)
    JT_r = t(J) %*% r
    JT_J = (t(J) %*% J) + (lambda * diag(2))
    h = solve(JT_J, JT_r)
    beta_new = beta + h
    rho = (S1(beta, x, y) - S1(beta_new, x, y)) / sum(h * (lambda * h + JT_r))
    cat("Iteration ", i, ": beta1 = ", round(beta[1], 4),
        "  beta2 = ", round(beta[2], 4),
        "  S = ", signif(S1(beta, x, y), 4), "  lambda = ", lambda, "  rho = ", 
        signif(rho, 3), "\n", sep = "")
    if (rho < 0){
      lambda = lambda * 10
    }
    else if (rho > 0){
      beta = beta_new
      if (rho < 0.25){
        lambda = lambda * 10
      }
      else if (rho > 0.75){
        lambda = lambda / 10
      }
    }
  }
}

##Comparing and plotting: THIS PART WAS MADE WITH CLAUDE CODE

# Save the printed lines of iteration_ex1 and read lambda, S and beta from them
out = capture.output(iteration_ex1(c(1, 0.1), 1, 12))
cat(out, sep = "\n")

get_value = function(name){
  as.numeric(sub(paste0(".* ", name, " = ([^ ]+).*"), "\\1", out))
}

lambdas = get_value("lambda")
errors = get_value("S")
beta_fit = c(get_value("beta1")[13], get_value("beta2")[13])   # last iteration

# Comparison with nls
fit_nls = nls(y ~ b1 * exp(-b2 * x), start = list(b1 = 0.1, b2 = 0.02))
print(fit_nls)

# Figure: fit, sequence of lambda and sequence of S
pdf("btc_fit.pdf", width = 10, height = 3.6)
par(mfrow = c(1, 3))
plot(x, y, xlab = "Lag (days)", ylab = "Autocorrelation", main = "Fit")
lines(x, model_e1(beta_fit, x), col = "red", lwd = 2)
iter = 0:12
plot(iter, lambdas, type = "b", log = "y", xlab = "Iteration",
     ylab = expression(lambda), main = expression(lambda))
plot(iter, errors, type = "b", log = "y", xlab = "Iteration",
     ylab = expression(S(beta)), main = expression(S(beta)))
dev.off()


## Model with too many parameters

model_e3 = function(b, x){
  b[1] * exp(-b[2]*x) + b[3] * exp(-b[4]*x)
}

jacobian3 = function(b, x){
  column_1 = exp(-b[2]*x)
  column_2 = -x*b[1]*exp(-b[2]*x)
  column_3 = exp(-b[4]*x)
  column_4 = -x*b[3]*exp(-b[4]*x)
  cbind(column_1, column_2, column_3, column_4)
}

res3 = function(b, x, y){
  y - model_e3(b, x)
}

S3 = function(b, x, y){
  sum(res3(b, x, y)^2)
}

iteration_ex3 = function(beta, lambda, n_iterations){ 
  for (i in 0:n_iterations){
    J = jacobian3(beta, x)
    r = res3(beta, x, y)
    JT_r = t(J) %*% r
    JT_J = (t(J) %*% J) + (lambda * diag(4))
    h = solve(JT_J, JT_r)
    beta_new = beta + h
    rho = (S3(beta, x, y) - S3(beta_new, x, y)) / sum(h * (lambda * h + JT_r))
    cat("Iteration ", i, ": beta1 = ", round(beta[1], 4),
        "  beta2 = ", round(beta[2], 4), "  beta3 = ", round(beta[3], 4),
        "  beta4 = ", round(beta[4], 4), "  S = ", signif(S3(beta, x, y), 4),
        "  lambda = ", lambda, "  rho = ", signif(rho, 3), "\n", sep = "")
    if (rho < 0){
      lambda = lambda * 10
    }
    else if (rho > 0){
      beta = beta_new
      if (rho < 0.25){
        lambda = lambda * 10
      }
      else if (rho > 0.75){
        lambda = lambda / 10
      }
    }
  }
}

# 1. Equal rates: J^T J is singular
J = jacobian3(c(0.06, 0.02, 0.06, 0.02), x)
try(solve(t(J) %*% J))

# 2. Similar rates: size of the Gauss-Newton step
b = c(0.06, 0.02, 0.06, 0.03)
J = jacobian3(b, x)
print(solve(t(J) %*% J, t(J) %*% res3(b, x, y)))

# 3. Same starting point, LM with gain ratio
iteration_ex3(b, 1, 40)

##Noisy data made by CLAUDE CODE
# Noisy data: add random noise and fit again
y_real = y
set.seed(1)
y = y_real + rnorm(60, 0, 0.05)
iteration_ex1(c(1, 0.1), 1, 9)
print(summary(nls(y ~ b1 * exp(-b2 * x), start = list(b1 = 0.1, b2 = 0.02))))
y = y_real
print(summary(nls(y ~ b1 * exp(-b2 * x), start = list(b1 = 0.1, b2 = 0.02))))









