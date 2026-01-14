# N Asset Efficient Frontier 

install.packages("quantmod") 
install.packages("PerformanceAnalytics") 
install.packages("quadprog") 
library(quantmod)
library(PerformanceAnalytics)
library(quadprog)
stocks <- c("AAPL", "MSFT", "GOOGL", "AMZN", "META", "JNJ", "V", "PG", "TSLA", "NVDA",
            "UNH", "HD", "DIS", "PYPL", "VZ", "NFLX", "PFE", "MRK", "KO", "PEP",
            "CSCO", "XOM", "INTC", "CMCSA", "ADBE", "ABT", "CRM", "NKE", "LLY", "MCD")

getSymbols(stocks, from = "2018-06-06", to = Sys.Date(), src = "yahoo")
stock_returns <- do.call(merge, lapply(stocks, function(x) dailyReturn(Cl(get(x)))))
colnames(stock_returns) <- stocks
mean_returns <- colMeans(stock_returns)
cov_matrix <- cov(stock_returns)

create_efficient_frontier <- function(mean_returns, cov_matrix, risk_free_rate = 0) { 
  n <- length(mean_returns) 
  Amat <- cbind(rep(1, n), mean_returns) # Matrix of constraints 
  bvec <- c(1, risk_free_rate) # Vector of constraints 
  
  # Store results 
  eff_points <- seq(from = min(mean_returns), to = max(mean_returns), length.out = 100) 
  eff_weights <- matrix(NA, nrow = 100, ncol = n) 
  eff_risks <- numeric(100) 
  eff_returns <- numeric(100) 
  for (i in 1:length(eff_points)) { 
    dvec <- rep(0, n) # This is the 'd' vector in the objective function 
    Dmat <- cov_matrix # This is the 'D' matrix in the objective function 
    meq <- 2 # Number of equality constraints 
    bvec[2] <- eff_points[i] # Update the expected return constraint 
    solution <- solve.QP(Dmat, dvec, Amat, bvec, meq) 
    eff_weights[i, ] <- solution$solution 
    eff_risks[i] <- sqrt(t(solution$solution) %*% cov_matrix %*% solution$solution) 
    eff_returns[i] <- sum(solution$solution * mean_returns) } 
  
  list(weights = eff_weights, risks = eff_risks, returns = eff_returns) } 

eff <- create_efficient_frontier(mean_returns, cov_matrix)

plot(eff$risks, eff$returns, type = "l", col = "blue", lwd = 2, 
     xlab = "Risk (Standard Deviation)", ylab = "Return", 
     main = "Efficient Frontier")
