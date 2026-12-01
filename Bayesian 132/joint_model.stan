// Z | X multivariate regression with a horseshoe prior on B
// Y | Z, X logistic regression with a horseshoe prior on gamma

data {
  int<lower=1> N;                     // number of patients
  int<lower=1> p;                     // number of non invasive covariates
  matrix[N, p] X;                     // non invasive covariates
  matrix[N, 4] Z;                     // invasive covariates
  array[N] int<lower=0, upper=1> Y;   // target HFpEF
  cholesky_factor_cov[4] L0_Sigma;    // lower Cholesky factor of the empirical covariance of Z (scale matrix of the inverse-Wishart prior)
}
transformed data {
  int<lower=1> q = 4 + p;             // total number of Y-predictors excluding intercept (Z + X)
  matrix[N, 1 + q] W_tilde;           // design matrix of the outcome model: [1, observed Z, X]
  W_tilde[:, 1] = rep_vector(1.0, N);
  W_tilde[:, 2:5] = Z;                // fixed indices: Z has 4 columns
  W_tilde[:, 6:(5 + p)] = X;
}
parameters {
  // Regression Z | X
  vector[4] B0;                       // intercepts
  matrix[p, 4] B_raw;                 // standardized coefficients
  matrix<lower=0>[p, 4] lambda_B;     // local scales
  real<lower=0> tau_B;                // global scale
  // Sigma
  cholesky_factor_cov[4] L_Sigma;     // Cholesky factor of the covariance of Z | X
  // Logistic Y | Z, X
  real gamma0;                        // intercept (not penalized)
  vector[q] gamma_raw;                // standardized slopes
  vector<lower=0>[q] lambda_gamma;    // local scales
  real<lower=0> tau_gamma;            // global scale
}
transformed parameters {
  matrix[p, 4] B;                     // coefficients of Z | X: B = B_raw * lambda_B * tau_B
  vector[q] gamma_slopes;             // slopes of Z (4) and X (p): gamma_raw * lambda_gamma * tau_gamma
  vector[1 + q] gamma;                // gamma[1] = gamma0, gamma[2:(1+q)] = slopes
  for (k in 1:4)
    B[, k] = B_raw[, k] .* lambda_B[, k] * tau_B;
  gamma_slopes = gamma_raw .* lambda_gamma * tau_gamma;
  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;
}
model {
  // Horseshoe on B: standard normal raw coefficients, half-Cauchy(0,1) local
  // and global scales
  B0 ~ normal(0, 5);
  to_vector(B_raw) ~ std_normal();
  to_vector(lambda_B) ~ cauchy(0, 1);
  tau_B ~ cauchy(0, 1);

  // Weak prior on intercept, horseshoe on all q slopes (Z and X together)
  gamma0 ~ normal(0, 5);
  gamma_raw ~ std_normal();
  lambda_gamma ~ cauchy(0, 1);
  tau_gamma ~ cauchy(0, 1);

  // Prior on Sigma: inverse-Wishart with nu = 6 = d + 2 (d = 4), scale matrix
  // given by the empirical covariance of Z
  L_Sigma ~ inv_wishart_cholesky(6, L0_Sigma);

  // Likelihood Z | X
  {
    matrix[N, 4] mu = rep_matrix(B0', N) + X * B;
    for (i in 1:N)
      Z[i]' ~ multi_normal_cholesky(mu[i]', L_Sigma);
  }

  // Likelihood Y | Z, X, with the OBSERVED Z
  Y ~ bernoulli_logit(W_tilde * gamma);
}
generated quantities {
  matrix[4, 4] Sigma = multiply_lower_tri_self_transpose(L_Sigma);  // covariance of Z | X
  vector[N] log_lik_Z;                // pointwise log-likelihood of Z | X
  vector[N] log_lik_Y;                // uses Z_rep: single-draw approximation of log p(Y | X)
  matrix[N, 4] Z_rep;                 // posterior predictive replicate of Z given X
  array[N] int<lower=0, upper=1> Y_rep;  // replicate of Y computed with Z_rep
  vector[N] log_lik_Y_cond;           // log p(Y | observed Z, X): used only for WAIC/LOO of Y
  vector[N] Y_prob;                   // probability of HFpEF computed with Z_rep (not with the observed Z)
  {
    matrix[N, 4] mu = rep_matrix(B0', N) + X * B;
    for (i in 1:N) {
      row_vector[1 + q] w_rep;

      log_lik_Z[i] = multi_normal_cholesky_lpdf(Z[i]' | mu[i]', L_Sigma);
      Z_rep[i] = multi_normal_cholesky_rng(mu[i]', L_Sigma)';

      w_rep[1] = 1.0;
      w_rep[2:5] = Z_rep[i];
      w_rep[6:(5 + p)] = X[i];

      real eta = w_rep * gamma;
      Y_prob[i] = inv_logit(eta);
      Y_rep[i] = bernoulli_logit_rng(eta);
      log_lik_Y[i] = bernoulli_logit_lpmf(Y[i] | eta);
      log_lik_Y_cond[i] = bernoulli_logit_lpmf(Y[i] | W_tilde[i] * gamma);
    }
  }
}
