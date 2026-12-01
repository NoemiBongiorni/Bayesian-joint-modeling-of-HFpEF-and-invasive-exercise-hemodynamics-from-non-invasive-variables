// Prediction model for joint_model_DP_LIO_RE_1234.stan
// Z_pred ~ MVN(B0 + B' X + b_Z, Sigma_resid), with b_Z drawn from the DP mixture for each new patient
// Y_prob and Y_pred from the logistic model evaluated at Z_pred (no random intercept on Y).

data {
  int<lower=1> N;                     // number of training patients (only for the dimension of w)
  int<lower=1> N_test;                // number of new patients
  int<lower=1> p;                     // number of non invasive covariates

  matrix[N_test, p] X_test;           // non invasive covariates of new patients

  int<lower=2> K;                     // number of DP components (same as the fit)
  vector<lower=0>[4] s_re;            // scales of the random intercepts (Z_1..Z_4), same as the fit
}

transformed data {
  int<lower=1> q = 4 + p;
}

parameters {
  // Same parameters as the fitted model
  vector[4] B0;
  matrix[p, 4] B;
  cov_matrix[4] Sigma_resid;

  real gamma0;
  vector[q] gamma_raw;
  vector<lower=0>[q] lambda_gamma;
  real<lower=0> tau_gamma;
  real<lower=0> c2_gamma;

  real<lower=0> nu_dp;
  vector<lower=0, upper=1>[K - 1] v_stick;
  real<lower=0> lambda;
  cov_matrix[4] Psi;
  array[K] cov_matrix[4] Sigma_k;
  matrix[4, K] z_mu;
  matrix[4, N] w;                     // not used in the predictions
}

transformed parameters {
  vector[q] gamma_slopes;
  vector[1 + q] gamma;

  vector[K] log_pi;
  matrix[4, K] mu_k;
  array[K] cholesky_factor_cov[4] L_k;

  {
    vector[q] lambda_tilde_gamma;

    for (j in 1:q) {
      lambda_tilde_gamma[j] =
        lambda_gamma[j]
        * sqrt(
            c2_gamma
            / (c2_gamma + square(tau_gamma * lambda_gamma[j]))
          );
    }

    gamma_slopes =
      gamma_raw .* lambda_tilde_gamma * tau_gamma;
  }

  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;

  // stick-breaking weights
  {
    real log_rem = 0.0;

    for (k in 1:(K - 1)) {
      log_pi[k] = log(v_stick[k]) + log_rem;
      log_rem += log1m(v_stick[k]);
    }

    log_pi[K] = log_rem;
  }

  for (k in 1:K) {
    L_k[k] = cholesky_decompose(Sigma_k[k]);

    mu_k[:, k] =
      (L_k[k] * z_mu[:, k]) / sqrt(lambda);
  }
}

model {
}

generated quantities {
  matrix[N_test, 4] Z_pred;                    // invasive variables predicted from X only
  array[N_test] int<lower=0, upper=1> Y_pred;  // binary prediction
  vector[N_test] Y_prob;                       // probability of HFpEF given Z_pred

  {
    matrix[N_test, 4] mu_test =
      rep_matrix(B0', N_test) + X_test * B;

    matrix[4, 4] L_resid =
      cholesky_decompose(Sigma_resid);

    for (i in 1:N_test) {
      // new random-intercept vector drawn from the fitted mixture
      int k_new = categorical_rng(softmax(log_pi));

      vector[4] w_new =
        multi_normal_cholesky_rng(
          mu_k[:, k_new],
          L_k[k_new]
        );

      vector[4] b_new = s_re .* w_new;

      vector[4] z =
        multi_normal_cholesky_rng(
          mu_test[i]' + b_new,
          L_resid
        );

      row_vector[1 + q] w_i;
      real eta;

      w_i[1] = 1.0;
      w_i[2:5] = z';
      w_i[6:(5 + p)] = X_test[i];

      // No random intercept on Y (j5 = 0): the linear predictor has only the fixed part
      eta = w_i * gamma;

      Z_pred[i] = z';
      Y_prob[i] = inv_logit(eta);
      Y_pred[i] = bernoulli_logit_rng(eta);
    }
  }
}