//Part 1 data block
//Temp, a predictor, indicate observed temperature difference
//height, a response, indicate observed mean tree height
//lower=1 : minimum value=1
data {
  int<lower=1> N;
  vector[N] Temp;
  vector[N] height;
}

//Part 2 parameters block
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
  sigma ~ exponential (1);
//set the equation used for calculating the expected log (height)
  vector [N] mu = alpha + beta1*Temp + beta2 * Temp^2 
//Likelihood
  log(height) ~ normal(mu,sigma);
}

//Part 4: Posterior predictive simulation
generated quantities {
//Create a vector to store N simulated observations
vector [N] height_pred;

  for  (n in 1:N) {
//Generates random mu and height from normal distribution
    real mu_pred[n] = alpha + beta1*Temp[n] + beta2 * Temp[n]^2;
    real log_height_pred[n] = normal_rng (mu_pred, sigma);
// Convert the log value back to the original hieght scale
    height_pred[n]=exp(log_height_pred);
  }
}