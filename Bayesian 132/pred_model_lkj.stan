// Prediction model for joint_model_lkj.stan
// Z_pred ~ MVN(B0 + B' X, Sigma)
// Y_prob and Y_pred from the logistic model evaluated at Z_pred.

data {
  int<lower=1> N_test;
  int<lower=1> p;
  matrix[N_test, p] X_test;
}
transformed data {
  int<lower=1> q = 4 + p;
}
// Same parameters as the fitted model
parameters {
  vector[4] B0;
  matrix[p, 4] B_raw;
  matrix<lower=0>[p, 4] lambda_B;
  real<lower=0> tau_B;
  cholesky_factor_corr[4] L_Omega;
  vector<lower=0>[4] sigma_Z;
  real gamma0;
  vector[q] gamma_raw;
  vector<lower=0>[q] lambda_gamma;
  real<lower=0> tau_gamma;
}
transformed parameters {
  matrix[p, 4] B;
  vector[q] gamma_slopes;
  vector[1 + q] gamma;
  cholesky_factor_cov[4] L_Sigma;
  for (k in 1:4)
    B[, k] = B_raw[, k] .* lambda_B[, k] * tau_B;
  gamma_slopes = gamma_raw .* lambda_gamma * tau_gamma;
  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;
  L_Sigma = diag_pre_multiply(sigma_Z, L_Omega);
}
generated quantities {
  matrix[N_test, 4] Z_pred;                      // invasive variables predicted from X only
  array[N_test] int<lower=0, upper=1> Y_pred;
  vector[N_test] Y_prob;                         // probability of HFpEF given Z_pred
  {
    matrix[N_test, 4] mu_test = rep_matrix(B0', N_test) + X_test * B;
    matrix[N_test, 1 + q] W_tilde_test;
    
    W_tilde_test[:, 1] = rep_vector(1.0, N_test);
    for (i in 1:N_test) {
      row_vector[4] z = multi_normal_cholesky_rng(mu_test[i]', L_Sigma)';
      Z_pred[i] = z;
      W_tilde_test[i, 2:5] = z;
    }
    W_tilde_test[:, 6:(5 + p)] = X_test;
    
    for (i in 1:N_test) {
      real eta = W_tilde_test[i] * gamma;
      Y_prob[i] = inv_logit(eta);
      Y_pred[i] = bernoulli_logit_rng(eta);
    }
  }
}