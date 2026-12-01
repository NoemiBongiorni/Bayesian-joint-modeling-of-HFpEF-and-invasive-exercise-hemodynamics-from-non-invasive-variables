// Z | X multivariate regression without shrinkage on B, with a Dirichlet-process random intercept on ex_mPAWP
// Y | Z, X logistic regression with a regularized horseshoe prior and a Dirichlet-process random intercept
data {
  int<lower=1> N;                     // number of patients
  int<lower=1> p;                     // number of non invasive covariates
  matrix[N, p] X;                     // non invasive covariates
  matrix[N, 4] Z;                     // invasive covariates
  array[N] int<lower=0, upper=1> Y;   // target HFpEF

  // Cholesky factor of the inverse-Wishart scale matrix for Sigma_resid.
  cholesky_factor_cov[4] L0_Sigma;

  // Fixed dimension and mapping for this model: random intercepts on Z_1 and on the logit of Y
  int<lower=2, upper=2> d;
  array[d] int<lower=1, upper=5> re_idx;

  // Truncated stick-breaking DP: number of components
  int<lower=2> K;

  // LIO scaling factors for the selected random intercepts, in re_idx order.
  vector<lower=0>[d] s_re;

  // LIO hyperparameters, calibrated for dimension d.
  real<lower=1> a_lambda;
  real<lower=0> b_lambda;
  real<lower=2> k_T;
  real<lower=1> k_psi;
  matrix[d, d] S_psi;
}

transformed data {
  int<lower=1> q = 4 + p;             // number of Y-predictors excluding intercept (Z + X)
  matrix[N, 1 + q] W_tilde;           // design matrix of the outcome model: [1, observed Z, X]
  real slab_scale_gamma = 2;          // slab of the regularized horseshoe on gamma: scale 2,
  real slab_df_gamma = 4;             // 4 degrees of freedom (fixed)
  int Q = 100;                        // number of quadrature nodes
  vector[Q] x_q;                      // quadrature nodes for a standard normal
  matrix[4, 4] Sigma0;                // empirical covariance of Z
  matrix[4, d] A;                     // maps the d random intercepts to the 4 components of Z
  int j5 = 0;                         // position of the random intercept on Y in re_idx (0 if absent)

  Sigma0 = multiply_lower_tri_self_transpose(L0_Sigma);

  W_tilde[:, 1] = rep_vector(1.0, N);
  W_tilde[:, 2:5] = Z;
  W_tilde[:, 6:(5 + p)] = X;

  A = rep_matrix(0.0, 4, d);
  for (j in 1:d) {
    if (re_idx[j] <= 4) {
      A[re_idx[j], j] = 1.0;
    } else {
      j5 = j;
    }
  }

  // Midpoint quantiles for numerical integration over a standard normal.
  for (j in 1:Q) {
    x_q[j] = inv_Phi((j - 0.5) / Q);
  }

  // Enforce the intended mapping for each model file.
  if (re_idx[1] != 1 || re_idx[2] != 5) {
    reject("This file requires re_idx = {1,5}.");
  }
}

parameters {
  // Regression Z | X (no shrinkage)
  vector[4] B0;
  matrix[p, 4] B;
  cov_matrix[4] Sigma_resid;          // residual covariance of Z | X, random intercepts excluded

  // Logistic Y | Z, X (regularized horseshoe on the slopes)
  real gamma0;                        // intercept (not penalized)
  vector[q] gamma_raw;                // standardized slopes
  vector<lower=0>[q] lambda_gamma;    // local scales
  real<lower=0> tau_gamma;            // global scale
  real<lower=0> c2_gamma;             // slab variance

  // Dirichlet process on the random-intercept vectors
  real<lower=0> nu_dp;                // concentration parameter
  vector<lower=0, upper=1>[K - 1] v_stick;  // stick-breaking proportions

  // Normal-Wishart base measure, represented through covariance matrices.
  real<lower=0> lambda;
  cov_matrix[d] Psi;
  array[K] cov_matrix[d] Sigma_k;     // covariance of each mixture component
  matrix[d, K] z_mu;                  // standardized means of the components

  // Patient-specific standardized random-intercept vectors.
  matrix[d, N] w;
}

transformed parameters {
  vector[q] gamma_slopes;             // slopes of Z (4) and X (p)
  vector[1 + q] gamma;                // gamma[1] = gamma0, gamma[2:(1+q)] = slopes
  vector[K] log_pi;                   // log mixture weights (stick-breaking)
  vector[K] pi_dp;                    // mixture weights
  matrix[d, K] mu_k;                  // means of the components: L_k z_mu / sqrt(lambda)
  array[K] cholesky_factor_cov[d] L_k;
  matrix[d, N] re = diag_pre_multiply(s_re, w);  // random intercepts on the original scale: s_re * w
  matrix[4, N] re_Z = A * re;         // random intercepts entering the mean of Z
  vector[N] re_Y = rep_vector(0.0, N);  // random intercept entering the logit of Y

  {
    // regularized local scales: lambda_tilde = lambda * sqrt(c2 / (c2 + tau^2 lambda^2))
    vector[q] lambda_tilde_gamma;
    for (j in 1:q) {
      lambda_tilde_gamma[j] =
        lambda_gamma[j]
        * sqrt(c2_gamma / (c2_gamma + square(tau_gamma * lambda_gamma[j])));
    }
    gamma_slopes = gamma_raw .* lambda_tilde_gamma * tau_gamma;
  }

  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;

  if (j5 > 0) {
    re_Y = re[j5]';
  }

  // stick-breaking weights
  {
    real log_rem = 0.0;
    for (k in 1:(K - 1)) {
      log_pi[k] = log(v_stick[k]) + log_rem;
      log_rem += log1m(v_stick[k]);
    }
    log_pi[K] = log_rem;
  }
  pi_dp = exp(log_pi);

  for (k in 1:K) {
    L_k[k] = cholesky_decompose(Sigma_k[k]);
    mu_k[:, k] = (L_k[k] * z_mu[:, k]) / sqrt(lambda);
  }
}

model {
  // Weakly informative Gaussian priors on B0 and B (no shrinkage)
  B0 ~ normal(0, 5);
  to_vector(B) ~ normal(0, 5);
  // Inverse-Wishart with nu = 6 = d + 2 (d = 4), scale matrix from the empirical covariance of Z
  Sigma_resid ~ inv_wishart(6, Sigma0);
  gamma0 ~ normal(0, 5);

  // Regularized horseshoe on all q slopes (Z and X together)
  gamma_raw ~ std_normal();
  lambda_gamma ~ cauchy(0, 1);
  tau_gamma ~ cauchy(0, 1);
  c2_gamma ~ inv_gamma(
    slab_df_gamma / 2,
    slab_df_gamma / 2 * square(slab_scale_gamma)
  );

  // Dirichlet process: Gamma(1,1) on the concentration, Beta(1, nu) sticks
  nu_dp ~ gamma(1, 1);
  v_stick ~ beta(1, nu_dp);

  // LIO Gaussian DPM prior. Hyperparameters are dimension-specific.
  lambda ~ gamma(a_lambda, b_lambda);
  Psi ~ wishart(k_psi, S_psi);
  for (k in 1:K) {
    Sigma_k[k] ~ inv_wishart(k_T, Psi);
  }
  to_vector(z_mu) ~ std_normal();

  // Marginalize the discrete mixture allocation indicators.
  for (i in 1:N) {
    vector[K] lp_w;
    for (k in 1:K) {
      lp_w[k] = log_pi[k]
        + multi_normal_cholesky_lpdf(w[:, i] | mu_k[:, k], L_k[k]);
    }
    target += log_sum_exp(lp_w);
  }

  // Joint likelihood: four correlated continuous outcomes and binary HFpEF.
  {
    matrix[N, 4] mu_Z = rep_matrix(B0', N) + X * B;
    // Likelihood Z | X
    for (i in 1:N) {
      Z[i]' ~ multi_normal_cholesky(
        mu_Z[i]' + re_Z[:, i],
        cholesky_decompose(Sigma_resid)
      );
    }
    // Likelihood Y | Z, X with the OBSERVED Z
    Y ~ bernoulli_logit(W_tilde * gamma + re_Y);
  }
}

generated quantities {
  matrix[4, 4] Sigma = Sigma_resid;   // residual covariance of Z | X, random intercepts excluded
  vector[N] log_lik_Z;                // log-likelihood of Z, mixture and random intercepts integrated out
  vector[N] log_lik_Y;                // log p(Y | Z, X), random intercept integrated out conditionally on Z
  vector[N] log_lik_YZ;               // log_lik_Z + log_lik_Y (used for joint LOO)

  array[N] int<lower=1, upper=K> z;   // cluster allocation of each training patient
  int n_clusters;                     // number of occupied components

  matrix[N, 4] Z_rep;                 // posterior predictive replicate of Z given X (new random intercepts)
  array[N] int<lower=0, upper=1> Y_rep;  // replicate of Y computed with Z_rep
  vector[N] Y_prob;                   // probability of HFpEF computed with Z_rep and a new random intercept

  {
    matrix[N, 4] mu_Z = rep_matrix(B0', N) + X * B;
    vector[N] eta_fixed = W_tilde * gamma;
    array[K] matrix[4, 4] LZ_k;       // Cholesky factor of the marginal covariance of Z, per component
    array[K] vector[4] mZ_shift_k;    // shift of the mean of Z induced by the random intercept, per component
    array[K] vector[4] g_k;           // regression coefficients of b_Y on Z, per component
    array[K] vector[4] cvu_k;         // covariance between Z and b_Y, per component
    array[K] real su_k;               // conditional sd of b_Y given Z, per component
    array[K] real mu_u_k;             // mean of b_Y, per component
    matrix[N, K] lp_w;                // log posterior weights of the allocation given w
    array[K] int counts = rep_array(0, K);

    // Component-specific marginal covariance of Z and, when present,
    // conditional distribution of the logistic random intercept given Z.
    for (k in 1:K) {
      matrix[d, d] LC = diag_pre_multiply(s_re, L_k[k]);
      matrix[d, d] C = multiply_lower_tri_self_transpose(LC);
      vector[d] mb = s_re .* mu_k[:, k];
      matrix[4, 4] SZ = Sigma + A * C * A';

      mZ_shift_k[k] = A * mb;
      LZ_k[k] = cholesky_decompose(SZ);

      cvu_k[k] = rep_vector(0.0, 4);
      g_k[k] = rep_vector(0.0, 4);
      su_k[k] = 0.0;
      mu_u_k[k] = 0.0;

      if (j5 > 0) {
        vector[d] cov_b5 = C[, j5];
        cvu_k[k] = A * cov_b5;
        g_k[k] = mdivide_left_spd(SZ, cvu_k[k]);
        su_k[k] = sqrt(fmax(
          C[j5, j5] - dot_product(cvu_k[k], g_k[k]),
          1e-12
        ));
        mu_u_k[k] = mb[j5];
      }

      for (i in 1:N) {
        lp_w[i, k] = log_pi[k]
          + multi_normal_cholesky_lpdf(w[:, i] | mu_k[:, k], L_k[k]);
      }
    }

    for (i in 1:N) {
      vector[K] lpz;
      vector[K] lw;
      vector[K] lY = rep_vector(negative_infinity(), K);
      real sgn = 2.0 * Y[i] - 1.0;

      // log-likelihood of Z under each component
      for (k in 1:K) {
        lpz[k] = multi_normal_cholesky_lpdf(
          Z[i]' | mu_Z[i]' + mZ_shift_k[k], LZ_k[k]
        );
      }

      log_lik_Z[i] = log_sum_exp(log_pi + lpz);
      lw = log_pi + lpz - log_lik_Z[i];   // component weights given Z

      if (j5 == 0) {
        // No random intercept in the logistic equation.
        log_lik_Y[i] = bernoulli_logit_lpmf(Y[i] | eta_fixed[i]);
      } else {
        // Integrate the logistic random intercept conditional on Z and
        // average over component probabilities conditional on Z.
        for (k in 1:K) {
          real m_u = mu_u_k[k]
            + dot_product(g_k[k],
                Z[i]' - mu_Z[i]' - mZ_shift_k[k]);
          vector[Q] lq;
          for (j in 1:Q) {
            real eta_q = eta_fixed[i] + m_u + su_k[k] * x_q[j];
            lq[j] = log_inv_logit(sgn * eta_q);
          }
          lY[k] = lw[k] + log_sum_exp(lq) - log(Q);
        }
        log_lik_Y[i] = log_sum_exp(lY);
      }

      log_lik_YZ[i] = log_lik_Z[i] + log_lik_Y[i];

      // cluster allocation given w
      z[i] = categorical_rng(softmax(lp_w[i]'));
      counts[z[i]] += 1;

      // Replicate a new random-intercept vector from the fitted mixture.
      {
        int k_new = categorical_rng(softmax(log_pi));
        vector[d] w_new = multi_normal_cholesky_rng(
          mu_k[:, k_new], L_k[k_new]
        );
        vector[d] b_new = s_re .* w_new;
        vector[4] bZ_new = A * b_new;
        real bY_new = 0.0;
        vector[4] zr;
        real eta_rep;

        if (j5 > 0) {
          bY_new = b_new[j5];
        }

        zr = multi_normal_cholesky_rng(
          mu_Z[i]' + bZ_new,
          cholesky_decompose(Sigma_resid)
        );

        eta_rep = eta_fixed[i] + bY_new;
        // The logistic design uses replicated invasive outcomes.
        eta_rep += dot_product(gamma[2:5], zr - Z[i]');
        Z_rep[i] = zr';
        Y_prob[i] = inv_logit(eta_rep);
        Y_rep[i] = bernoulli_logit_rng(eta_rep);
      }
    }

    n_clusters = 0;
    for (k in 1:K) {
      n_clusters += (counts[k] > 0);
    }
  }
}