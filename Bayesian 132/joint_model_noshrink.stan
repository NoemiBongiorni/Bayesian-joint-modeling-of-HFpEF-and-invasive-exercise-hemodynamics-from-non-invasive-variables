// Z | X multivariate regression without shrinkage on B
// Y | Z, X logistic regression with a regularized horseshoe prior

data {
  int<lower=1> N;                     // number of patients
  int<lower=1> p;                     // number of non invasive covariates
  matrix[N, p] X;                     // non invasive covariates
  matrix[N, 4] Z;                     // invasive covariates
  array[N] int<lower=0, upper=1> Y;   // target HFpEF
  cholesky_factor_cov[4] L0_Sigma;    // lower Cholesky factor of the empirical covariance of Z: scale matrix of the inverse-Wishart prior on Sigma
}
transformed data {
  int<lower=1> q = 4 + p;             // total number of Y-predictors excluding intercept (Z + X)
  matrix[N, 1 + q] W_tilde;           // design matrix of the outcome model: [1, observed Z, X]
  W_tilde[:, 1] = rep_vector(1.0, N);
  W_tilde[:, 2:5] = Z;
  W_tilde[:, 6:(5 + p)] = X;
  // Slab of the regularized horseshoe: scale 2, 4 degrees of freedom (fixed)
  real slab_scale_gamma = 2;
  real slab_df_gamma = 4;
}
parameters {
  // Regression Z | X
  vector[4] B0;
  matrix[p, 4] B;
  // Sigma
  cholesky_factor_cov[4] L_Sigma;
  // Logistic Y | Z, X
  real gamma0;
  vector[q] gamma_raw;
  vector<lower=0>[q] lambda_gamma;
  real<lower=0> tau_gamma;
  real<lower=0> c2_gamma;
}
transformed parameters {
  vector[q] gamma_slopes;
  vector[1 + q] gamma;
  {
    vector[q] lambda_tilde_gamma;
    for (j in 1:q)
      lambda_tilde_gamma[j] = lambda_gamma[j] * sqrt(c2_gamma / (c2_gamma + tau_gamma^2 * lambda_gamma[j]^2));
    gamma_slopes = gamma_raw .* lambda_tilde_gamma * tau_gamma;
  }
  // gamma[1] = gamma0 (intercept, not penalized); gamma[2:(1+q)] = slopes of Z (4) and X (p)
  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;
}
model {
  // Gaussian priors for Z | X coefficients
  // Weakly informative Gaussian priors, no shrinkage
  B0 ~ normal(0, 5);
  to_vector(B) ~ normal(0, 5);

  // Weak prior on intercept, regularized horseshoe on all q slopes (Z and X together)
  gamma0 ~ normal(0, 5);
  gamma_raw ~ std_normal();
  lambda_gamma ~ cauchy(0, 1);
  // Global shrinkage: half-Cauchy(0,1)
  tau_gamma ~ cauchy(0, 1);
  c2_gamma ~ inv_gamma(slab_df_gamma / 2, slab_df_gamma / 2 * slab_scale_gamma^2);

  // Prior on Sigma
  // nu = 6 = d + 2 (d = 4): prior mean equals the empirical covariance
  L_Sigma ~ inv_wishart_cholesky(6, L0_Sigma);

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
  matrix[N, 4] Z_rep;               // Posterior predictive replicate of Z given X
  
  // Y_prob and Y_rep are computed with Z_rep, not with the observed Z
  vector[N] Y_prob;
  array[N] int<lower=0, upper=1> Y_rep;
  
  // Uses Z_rep: single-draw approximation of the marginal likelihood of Y given X
  vector[N] log_lik_Y;
  
  // log p(Y | observed Z, X): used just for WAIC/LOO of Y
  vector[N] log_lik_Y_cond;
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