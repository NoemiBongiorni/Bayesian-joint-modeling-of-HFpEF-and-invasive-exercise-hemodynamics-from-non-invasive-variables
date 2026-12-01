// Z | X multivariate regression with a horseshoe prior on B, LKJ prior on the correlation of Sigma
// Y | Z, X logistic regression with a horseshoe prior on gamma

data {
  int<lower=1> N;                     // number of patients
  int<lower=1> p;                     // number of non invasive covariates
  matrix[N, p] X;                     // non invasive covariates
  matrix[N, 4] Z;                     // invasive covariates
  array[N] int<lower=0, upper=1> Y;   // target HFpEF
  cholesky_factor_cov[4] L0_Sigma;    // not used in this model (kept for compatibility with the other variants)
}
transformed data {
  int<lower=1> q = 4 + p;             // total number of Y-predictors excluding intercept (Z + X)
  matrix[N, 1 + q] W_tilde;           // intercept, Z, X combined
  W_tilde[:, 1] = rep_vector(1.0, N);
  W_tilde[:, 2:5] = Z;
  W_tilde[:, 6:(5 + p)] = X;
}
parameters {
  // Regression Z | X
  vector[4] B0;
  matrix[p, 4] B_raw;
  matrix<lower=0>[p, 4] lambda_B;
  real<lower=0> tau_B;
  // Sigma
  cholesky_factor_corr[4] L_Omega;    // Cholesky factor of the correlation matrix of Z | X
  vector<lower=0>[4] sigma_Z;         // standard deviations of Z | X
  // Logistic Y | Z, X
  real gamma0;
  vector[q] gamma_raw;
  vector<lower=0>[q] lambda_gamma;
  real<lower=0> tau_gamma;
}
transformed parameters {
  matrix[p, 4] B;
  vector[q] gamma_slopes;
  vector[1 + q] gamma;
  cholesky_factor_cov[4] L_Sigma;     // Cholesky factor of the covariance: diag(sigma_Z) * L_Omega
  for (k in 1:4)
    B[, k] = B_raw[, k] .* lambda_B[, k] * tau_B;
  gamma_slopes = gamma_raw .* lambda_gamma * tau_gamma;
  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;
  L_Sigma = diag_pre_multiply(sigma_Z, L_Omega);
}
model {
  // Weak prior on the intercepts B0, horseshoe on B
  B0 ~ normal(0, 5);
  to_vector(B_raw) ~ std_normal();
  to_vector(lambda_B) ~ cauchy(0, 1);
  tau_B ~ cauchy(0, 1);

  // Weak prior on intercept, horseshoe on all q slopes (Z and X together)
  gamma0 ~ normal(0, 5);
  gamma_raw ~ std_normal();
  lambda_gamma ~ cauchy(0, 1);
  tau_gamma ~ cauchy(0, 1);

  // LKJ(2) on the correlation (mild shrinkage towards identity), half-Cauchy(0, 2.5) on the scales
  L_Omega ~ lkj_corr_cholesky(2);
  sigma_Z ~ cauchy(0, 2.5);

  // Regression likelihood Z | X
  {
    matrix[N, 4] mu = rep_matrix(B0', N) + X * B;
    for (i in 1:N)
      Z[i]' ~ multi_normal_cholesky(mu[i]', L_Sigma);
  }

  // Logistic likelihood Y | Z, X (uses OBSERVED Z, needed to correctly estimate gamma)
  Y ~ bernoulli_logit(W_tilde * gamma);
}
generated quantities {
  matrix[4, 4] Sigma = multiply_lower_tri_self_transpose(L_Sigma);
  vector[N] log_lik_Z;
  vector[N] log_lik_Y;
  vector[N] log_lik_Y_cond;
  matrix[N, 4] Z_rep;
  array[N] int Y_rep;
  vector[N] Y_prob;
  {
    matrix[N, 4] mu = rep_matrix(B0', N) + X * B;
    for (i in 1:N) {
      row_vector[1 + q] w_rep;
      Z_rep[i] = multi_normal_cholesky_rng(mu[i]', L_Sigma)';

      w_rep[1] = 1.0;
      w_rep[2:5] = Z_rep[i];
      w_rep[6:(5 + p)] = X[i];

      real eta = w_rep * gamma;
      Y_prob[i] = inv_logit(eta);
      Y_rep[i] = bernoulli_logit_rng(eta);
      log_lik_Y_cond[i] = bernoulli_logit_lpmf(Y[i] | W_tilde[i] * gamma);
      log_lik_Z[i] = multi_normal_cholesky_lpdf(Z[i]' | mu[i]', L_Sigma);
      log_lik_Y[i] = bernoulli_logit_lpmf(Y[i] | eta);
    }
  }
}