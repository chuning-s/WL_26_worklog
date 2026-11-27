//Part 1 data block
//Temp, a predictor, indicate observed temperature difference
//height, a response, indicate observed mean tree height
//lower=0 : minimum value=0
data {
  int<lower=1> N;
  vector[N] Temp;
  vector[N] height;
}

//Part 2 parameters block
//theta=(alpha, beta1, beta2, sigma)
//alpha: unknown intercept, baseline height when MAT difference=0
//beta1: unknown linear coefficient
//beta2: unknown quadratic coefficient
//sigma: SD, how much heights vary around their expected values
parameters {
  real alpha;
  real beta1;
  real beta2;
  real<lower=0> sigma;
}

//Part 3 model block
model {
  //Set prior distributions (privious understanding about each parameter)
  alpha ~ normal(5,3);
  beta1 ~ normal(1,0.5);
  beta2 ~ normal(0,0.5);
//Sigma all positive value
  sigma ~ exponential (1);
//set the equation used for calculating the expected log (height)
  vector [N] mu = alpha + beta1*Temp + beta2 * Temp^2 
//Likelihood
  log(height) ~ normal(mu,sigma);
}

//Posterior predictive simulation
generated quantities {
vector [N] height_pred;

  for  (n in 1:N) {
//Calculate expected log(height)
    real mu_pred = alpha + beta1*Temp[n] + beta2 * Temp[n]^2;
    real log_height_pred = normal_rng (mu_pred, sigma);
// Convert the log value back to the original hieght scale
    height_pred[n]=exp(log_height_pred);
  }
}