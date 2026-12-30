###Èric Vargas Riera: Experiment 2

#Run Gauss–Newton and LM with several values of λ on the second toy example and on the first
#one from a poor starting point (e.g. β = (1,5), where Gauss–Newton diverges), and compare
#convergence. Plot the steps h(λ) in the plane as λ varies from 0 to large values.

##Variables 1st toy example

setwd("../../../../Users/ericv/Desktop/Matematicas/Project/figures/")

jacobian1 = function(b, x){
  column_1 = exp(-b[2]*x)
  column_2 = -x*b[1]*exp(-b[2]*x)
  cbind(column_1, column_2)
}

beta1 = c(1,5)
data_x1 = c(0,1,2)
data_y1 = c(2,1.2,0.7)
J1 = jacobian1(beta1, data_x1)

##Variables 2nd toy example
jacobian2 = function(b, x){
  column_1 = b[2] * x
  column_2 = b[1] * x
  cbind(column_1, column_2)
}

beta2 = c(1,1)
data_x2 = c(1,2)
data_y2 = c(2,4)
J2 = jacobian2(beta2, data_x2)

##Models
model_e1 = function(b, x){
  b[1] * exp(-b[2]*x)
}

model_e2 = function(b, x){
  b[1] * b[2] * x
}

#Residuals
res1 = function(b, x, y){
  y - model_e1(b, x)
}

res2 = function(b, x, y){
  y - model_e2(b, x)
}

#Real Error
S1 = function(b, x, y){
  sum(res1(b, x, y)^2)
}

S2 = function(b, x, y){
  sum(res2(b, x, y)^2)
}

##Iterations
#Exercise 1
iteration_ex1 = function(beta0, lambda, n_iterations){ 
  for (i in 0:n_iterations){
    J = jacobian1(beta0, data_x1)
    r = res1(beta0, data_x1, data_y1)
    JT_r = t(J) %*% r
    JT_J = (t(J) %*% J) + (lambda * diag(2))
    h = solve(JT_J, JT_r)
    beta0 = beta0 + h
    cat("Iteration ", i, ": beta1 = ", round(beta0[1], 4),
        "  beta2 = ", round(beta0[2], 4),
        "  S = ", signif(S1(beta0, data_x1, data_y1), 4), "  h = ", signif(h, 2),
        "\n", sep = "")
  }
}

#iteration_ex1(c(1, 0.1), 0,    5)
iteration_ex1(c(1, 5), 0,    20)
iteration_ex1(c(1, 5), 0.01, 20)
iteration_ex1(c(1, 5), 1,    20)
iteration_ex1(c(1, 5), 100,  20)

#Exercise 2
iteration_ex2 = function(beta0, lambda, n_iterations){
  for(i in 0:n_iterations){
    J = jacobian2(beta0, data_x2)
    r = res2(beta0, data_x2, data_y2)
    JT_r = t(J) %*% r
    JT_J = (t(J) %*% J) + (lambda * diag(2))
    h = solve(JT_J, JT_r)
    beta0 = beta0 + h
    cat("Iteration ", i, ": beta1 = ", round(beta0[1], 4),
        "  beta2 = ", round(beta0[2], 4),
        "  S = ", signif(S2(beta0, data_x2, data_y2), 4), "  h = ", signif(h, 2),
        "\n", sep = "")
  }
}

iteration_ex2(c(1, 1), 0,    20)
iteration_ex2(c(1, 1), 0.01,    20)
iteration_ex2(c(1, 1), 1,    20)
iteration_ex2(c(1, 1), 100,    20)

## Experiment 2: LM steps h(lambda) at beta = (1, 5), first toy example: MADE WITH CLAUDE CODE
x <- c(0, 1, 2)
y <- c(2, 1.2, 0.7)
beta <- c(1, 5)

# J, r, J^T J and J^T r do not depend on lambda: compute them once
J <- cbind(exp(-beta[2] * x), -x * beta[1] * exp(-beta[2] * x))
r <- y - beta[1] * exp(-beta[2] * x)
JTJ <- t(J) %*% J
JTr <- t(J) %*% r

# lambda = 0 (Gauss-Newton) plus 400 values on a logarithmic scale
lambdas <- c(0, 10^seq(-6, 4, length.out = 400))
h <- sapply(lambdas, function(l) solve(JTJ + l * diag(2), JTr))
h1 <- h[1, ]
h2 <- h[2, ]

marked <- c(0.01, 1, 100)
hm <- sapply(marked, function(l) solve(JTJ + l * diag(2), JTr))

pdf("h_lambda.pdf", width = 9, height = 4.5)
par(mfrow = c(1, 2))   # must come after pdf()

# Full path, from Gauss-Newton to the origin
plot(h1, h2, type = "l", xlab = expression(h[1]), ylab = expression(h[2]),
     main = expression("All" ~ lambda >= 0))
points(h1[1], h2[1], pch = 19)
text(h1[1], h2[1], expression(lambda == 0 ~ "(GN)"), pos = 2, cex = 0.9)
points(0, 0, pch = 1)

# Zoom on lambda >= 0.01
z <- lambdas >= 0.01
plot(h1[z], h2[z], type = "l", xlab = expression(h[1]), ylab = expression(h[2]),
     main = expression("Zoom:" ~ lambda >= 0.01),
     xlim = c(-0.25, 1.1), ylim = c(-0.9, 0.05))
# direction of J^T r (limit for large lambda)
arrows(0, 0, JTr[1], JTr[2], length = 0.08, lty = 2, col = "red")
points(hm[1, ], hm[2, ], pch = 19)
labels <- expression(lambda == 0.01, lambda == 1, lambda == 100)
text(hm[1, ], hm[2, ], labels, pos = c(2, 1, 1), cex = 0.9)

dev.off()
