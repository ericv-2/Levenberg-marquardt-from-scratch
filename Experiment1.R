###Èric Vargas Riera: Experiment 1

# Implement Gauss–Newton for the first toy example, print β and S at each iteration, and compare
# the result with an established nonlinear least squares routine. Check the Jacobian against finite
# differences.

##Variables
beta = c(1,0.1)
data_x = c(0,1,2)
data_y = c(2,1.2,0.7)

##Functions
model = function(b, x, y){
  b[1] * exp(-b[2]*x)
}

res = function(b, x, y){
  y - model(b, x)
}

S = function(b, x, y){
  sum(res(b, x, y)^2)
}

jacobian = function(b, x){
  column_1 = exp(-b[2]*x)
  column_2 = -x*b[1]*exp(-b[2]*x)
  cbind(column_1, column_2)
}

##Testing the exercise 1
print("Model, Residuals, S, Jacobian:")
print(model(beta, data_x, data_y))
print(res(beta, data_x, data_y))
print(S(beta, data_x, data_y))
print(jacobian(beta, data_x))

##Iterations
new_beta = beta
cat("Iteration 0: beta1 =", new_beta[1], " beta2 =", new_beta[2],
    " S =", S(new_beta, data_x, data_y), "\n")

for (i in 1:5){
  J = jacobian(new_beta, data_x)
  r = res(new_beta, data_x, data_y)
  JT_r = t(J) %*% r
  JT_J = t(J) %*% J
  h = solve(JT_J, JT_r)
  new_beta = new_beta + h
  cat("Iteration ", i, ": beta1 = ", round(new_beta[1], 4),
      "  beta2 = ", round(new_beta[2], 4),
      "  S = ", signif(S(new_beta, data_x, data_y), 4), "\n", sep = "")
}

##Established nonlinear least squares routine

data = data.frame(x=data_x, y=data_y)
nls(y ~ b1 * exp(-b2*x), data=data, start = list(b1=1, b2=0.1))

##Comparing with f(beta+s) to test if the Jacobian computed is correct.
s = 1e-6

jacobian_fd = function(b, x, s){
  c1 = ((b[1] + s) * exp(-b[2] * x) - model(b,x)) / s
  c2 = (b[1] * exp(-(b[2] + s) * x) - model(b,x)) / s
  cbind(c1, c2)
}

print(jacobian(beta, data_x) - jacobian_fd(beta, data_x, s))






    
    