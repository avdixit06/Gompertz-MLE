data <- scan("fort.68")
n <- length(data)

# SCORE FUNCTION
score <- function(alpha, lambda, x) {
  u <- exp(-lambda * x)
  v <- 1 - u
  
  d_alpha <- length(x)/alpha + sum(log(v))
  d_lambda <- length(x)/lambda - sum(x) + (alpha - 1)*sum(x * u / v)
  
  return(c(d_alpha, d_lambda))
}

# HESSIAN FUNCTION
hessian <- function(alpha, lambda, x) {
  u <- exp(-lambda * x)
  v <- 1 - u
  
  d2_alpha <- -length(x)/(alpha^2)
  
  d2_lambda <- -length(x)/(lambda^2) + 
    (alpha - 1)*sum(x^2 * u * (-1/v - u/v^2))
  
  d_alpha_lambda <- sum(x * u / v)
  
  H <- matrix(c(d2_alpha, d_alpha_lambda,
                d_alpha_lambda, d2_lambda), 2, 2)
  
  return(H)
}

# NEWTON-RAPHSON FUNCTION
NR <- function(x, alpha_init=2, lambda_init=0.5, tol=1e-8, max_iter=100) {
  
  alpha <- alpha_init
  lambda <- lambda_init
  
  history <- data.frame(
    Iteration = 0,
    alpha = alpha,
    lambda = lambda,
    d_alpha = NA,
    d_lambda = NA
  )
  
  for (i in 1:max_iter) {
    
    grad <- score(alpha, lambda, x)
    H <- hessian(alpha, lambda, x)
    
    if (det(H) == 0) stop("Singular Hessian")
    
    update <- solve(H, grad)
    
    alpha_new <- alpha - update[1]
    lambda_new <- lambda - update[2]
    
    d_alpha <- abs(alpha_new - alpha)
    d_lambda <- abs(lambda_new - lambda)
    
    history <- rbind(history, data.frame(
      Iteration = i,
      alpha = alpha_new,
      lambda = lambda_new,
      d_alpha = d_alpha,
      d_lambda = d_lambda
    ))
    
    if (max(d_alpha, d_lambda) < tol) {
      return(list(alpha=alpha_new, lambda=lambda_new, iter=i, history=history))
    }
    
    alpha <- alpha_new
    lambda <- lambda_new
  }
  
  return(NULL)
}

# RUN NR FOR ORIGINAL DATA
res <- NR(data)
print(res$history)

alpha_hat <- res$alpha
lambda_hat <- res$lambda

cat("MLE alpha =", alpha_hat, "\n")
cat("MLE lambda =", lambda_hat, "\n")
cat("Iterations =", res$iter, "\n")

# STANDARD ERRORS
H_final <- hessian(alpha_hat, lambda_hat, data)
var_cov <- solve(-H_final)

se_alpha <- sqrt(var_cov[1,1])
se_lambda <- sqrt(var_cov[2,2])

cat("SE alpha =", se_alpha, "\n")
cat("SE lambda =", se_lambda, "\n")

# WALD CONFIDENCE INTERVAL
ci_alpha <- c(alpha_hat - 1.96*se_alpha, alpha_hat + 1.96*se_alpha)
ci_lambda <- c(lambda_hat - 1.96*se_lambda, lambda_hat + 1.96*se_lambda)

cat("Wald CI alpha:", ci_alpha, "\n")
cat("Wald CI lambda:", ci_lambda, "\n")

# BOOTSTRAP 
set.seed(42)
B <- 1000

boot_alpha <- c()
boot_lambda <- c()

for (b in 1:B) {
  
  sample_data <- sample(data, replace = TRUE)
  
  result <- tryCatch({
    
    res_b <- NR(sample_data, alpha_hat, lambda_hat, tol=1e-6, max_iter=50)
    
    if (!is.null(res_b) && 
        is.finite(res_b$alpha) && 
        is.finite(res_b$lambda)) {
      
      boot_alpha <- c(boot_alpha, res_b$alpha)
      boot_lambda <- c(boot_lambda, res_b$lambda)
    }
    
  }, error = function(e) NULL)
}

# BOOTSTRAP RESULTS
cat("Successful bootstrap samples =", length(boot_alpha), "\n")

boot_ci_alpha <- quantile(boot_alpha, c(0.025, 0.975))
boot_ci_lambda <- quantile(boot_lambda, c(0.025, 0.975))

cat("Bootstrap CI alpha:", boot_ci_alpha, "\n")
cat("Bootstrap CI lambda:", boot_ci_lambda, "\n")
