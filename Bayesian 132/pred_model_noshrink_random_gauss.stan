// Prediction model for joint_model_noshrink_random_gauss.stan
// Z_pred ~ MVN(B0 + B' X + b_Z, Sigma), with b_Z ~ N(0, tau_re^2) drawn for each new patient
// Y_prob and Y_pred from the logistic model evaluated at Z_pred (Y_prob marginalized over the random intercept on Y by quadrature)

data {
  int<lower=1> N;                       // number of training patients (only for the dimension of z_re)
  int<lower=1> N_test;                  // number of new patients
  int<lower=1> p;                       // number of non invasive covariates
  matrix[N_test, p] X_test;             // non invasive covariates of new patients

  int<lower=0, upper=5> M;              // number of random intercepts (M = 0 would be the base model)
  array[M] int<lower=1, upper=5> re_idx;  // 1..4 = intercept of Z_1..Z_4, 5 = intercept of the logit of Y
}
transformed data {
  int<lower=1> q = 4 + p;
  int K = 200;                          // number of quadrature nodes
  vector[K] x_q;                        // quadrature nodes: x_q[k] = Phi^{-1}((k - 0.5) / K)
  for (k in 1:K)
    x_q[k] = inv_Phi((k - 0.5) / K);
}
parameters {
  // Same parameters as the fitted model
  vector[4] B0;
  matrix[p, 4] B;
  cholesky_factor_cov[4] L_Sigma;
  real gamma0;
  vector[q] gamma_raw;
  vector<lower=0>[q] lambda_gamma;
  real<lower=0> tau_gamma;
  real<lower=0> c2_gamma;

  // only to match the fit (not used in the predictions)
  vector<lower=0>[M] tau_re;
  matrix[M, N] z_re;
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
  matrix[N_test, 4] Z_pred;                    // invasive variables predicted from X only (variance Sigma + diag(tau_re^2))
  array[N_test] int<lower=0, upper=1> Y_pred;  // binary prediction, with a sampled random intercept b_Y
  vector[N_test] Y_prob;                       // probability of HFpEF given Z_pred
  {
    matrix[N_test, 4] mu_test = rep_matrix(B0', N_test) + X_test * B;
    matrix[N_test, 1 + q] W_tilde_test;        // design matrix: [1, Z_pred, X_test]
    vector[N_test] b_Y = rep_vector(0.0, N_test);  // sampled random intercept on Y for each new patient
    real sd_re_Y = 0.0;                        // scale of the random intercept on Y (0 if absent)

    for (j in 1:M)
      if (re_idx[j] == 5)
        sd_re_Y = tau_re[j];

    W_tilde_test[:, 1] = rep_vector(1.0, N_test);
    for (i in 1:N_test) {
      vector[4] b_Z = rep_vector(0.0, 4);      // random intercepts on Z for a new patient

      for (j in 1:M) {
        if (re_idx[j] <= 4)
          b_Z[re_idx[j]] = normal_rng(0, tau_re[j]);
        else
          b_Y[i] = normal_rng(0, tau_re[j]);
      }

      row_vector[4] z = multi_normal_cholesky_rng(mu_test[i]' + b_Z, L_Sigma)';
      Z_pred[i] = z;
      W_tilde_test[i, 2:5] = z;
    }
    W_tilde_test[:, 6:(5 + p)] = X_test;

    for (i in 1:N_test) {
      real eta = W_tilde_test[i] * gamma;

      // marginal probability over b_Y (quadrature); if sd = 0 it is inv_logit(eta)
      if (sd_re_Y > 0)
        Y_prob[i] = mean(inv_logit(eta + sd_re_Y * x_q));
      else
        Y_prob[i] = inv_logit(eta);

      Y_pred[i] = bernoulli_logit_rng(eta + b_Y[i]);
    }
  }
}