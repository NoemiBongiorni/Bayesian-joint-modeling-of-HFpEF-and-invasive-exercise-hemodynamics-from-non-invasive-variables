// Prediction model for joint_model_noshrink.stan
// Z_pred ~ MVN(B0 + B' X, Sigma)
// Y_prob and Y_pred from the logistic model evaluated at Z_pred.

data {
  int<lower=1> N_test;                // number of new patients
  int<lower=1> p;                     // number of non invasive covariates
  matrix[N_test, p] X_test;           // non invasive covariates of new patients
}
transformed data {
  int<lower=1> q = 4 + p;             // total number of Y-predictors excluding intercept (Z + X)
}
parameters {
  // Same parameters as the fitted model 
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
  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;
}
generated quantities {
  matrix[N_test, 4] Z_pred;                    // predicted invasive variables
  vector[N_test] Y_prob;                       // probability of HFpEF given Z_pred
  array[N_test] int<lower=0, upper=1> Y_pred;  // binary prediction
  {
    matrix[N_test, 4] mu_test = rep_matrix(B0', N_test) + X_test * B;
    for (i in 1:N_test) {
      row_vector[1 + q] w;

      // Z is predicted from X only (invasive variables are not available)
      Z_pred[i] = multi_normal_cholesky_rng(mu_test[i]', L_Sigma)';

      w[1] = 1.0;
      w[2:5] = Z_pred[i];
      w[6:(5 + p)] = X_test[i];

      real eta = w * gamma;
      Y_prob[i] = inv_logit(eta);
      Y_pred[i] = bernoulli_logit_rng(eta);
    }
  }
}