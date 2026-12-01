// Z | X multivariate regression without shrinkage on B, with Gaussian random intercepts
// Y | Z, X logistic regression with a regularized horseshoe prior and a Gaussian random intercept

functions {
  // log p(y | eta, b ~ N(0, sd_b^2)) with b integrated out by midpoint quadrature
  // (K nodes x_q); if sd_b = 0 it reduces to bernoulli_logit_lpmf
  real bern_logit_marg_lpmf(int y, real eta, real sd_b, vector x_q) {
    int K = rows(x_q);
    vector[K] lp;
    real sgn = 2.0 * y - 1.0;
    if (sd_b <= 0)
      return bernoulli_logit_lpmf(y | eta);
    for (k in 1:K)
      lp[k] = log_inv_logit(sgn * (eta + sd_b * x_q[k]));
    return log_sum_exp(lp) - log(K);
  }
}
data {
  int<lower=1> N;                     // number of patients
  int<lower=1> p;                     // number of non invasive covariates
  matrix[N, p] X;                     // non invasive covariates
  matrix[N, 4] Z;                     // invasive covariates
  array[N] int<lower=0, upper=1> Y;   // target HFpEF
  cholesky_factor_cov[4] L0_Sigma;    // lower Cholesky factor of the empirical covariance of Z (scale matrix of the inverse-Wishart prior)

  // random intercepts: M = number of random intercepts
  // re_idx: 1..4 = intercept of Z_1..Z_4, 5 = intercept of the logit of Y
  int<lower=0, upper=5> M;
  array[M] int<lower=1, upper=5> re_idx;
}
transformed data {
  int<lower=1> q = 4 + p;             // number of Y-predictors excluding intercept (Z + X)
  matrix[N, 1 + q] W_tilde;           // design matrix of the outcome model: [1, observed Z, X]
  real slab_scale_gamma = 2;          // slab of the regularized horseshoe on gamma: scale 2,
  real slab_df_gamma = 4;             // 4 degrees of freedom (fixed)
  int K = 200;                        // number of quadrature nodes
  vector[K] x_q;                      // quadrature nodes: x_q[k] = Phi^{-1}((k - 0.5) / K)

  W_tilde[:, 1] = rep_vector(1.0, N);
  W_tilde[:, 2:5] = Z;
  W_tilde[:, 6:(5 + p)] = X;

  // check that re_idx has no duplicates
  if (M > 1)
    for (j in 2:M)
      for (k in 1:(j - 1))
        if (re_idx[j] == re_idx[k])
          reject("re_idx contains duplicate indices.");

  for (k in 1:K)
    x_q[k] = inv_Phi((k - 0.5) / K);
}
parameters {
  // Regression Z | X (no shrinkage)
  vector[4] B0;
  matrix[p, 4] B;
  cholesky_factor_cov[4] L_Sigma;

  // Logistic Y | Z, X (regularized horseshoe on the slopes)
  real gamma0;                        // intercept (not penalized)
  vector[q] gamma_raw;                // standardized slopes
  vector<lower=0>[q] lambda_gamma;    // local scales
  real<lower=0> tau_gamma;            // global scale
  real<lower=0> c2_gamma;             // slab variance

  // random intercepts (non-centered); dimension 0 if M = 0
  vector<lower=0>[M] tau_re;          // scales of the random intercepts
  matrix[M, N] z_re;                  // standardized random effects, one row per random intercept
}
transformed parameters {
  vector[q] gamma_slopes;             // slopes of Z (4) and X (p)
  vector[1 + q] gamma;                // gamma[1] = gamma0, gamma[2:(1+q)] = slopes
  matrix[M, N] re;                    // random intercepts: tau_re * z_re
  {
    // regularized local scales: lambda_tilde = lambda * sqrt(c2 / (c2 + tau^2 lambda^2))
    vector[q] lambda_tilde_gamma;
    for (j in 1:q)
      lambda_tilde_gamma[j] = lambda_gamma[j] * sqrt(c2_gamma / (c2_gamma + tau_gamma^2 * lambda_gamma[j]^2));
    gamma_slopes = gamma_raw .* lambda_tilde_gamma * tau_gamma;
  }
  gamma[1] = gamma0;
  gamma[2:(1 + q)] = gamma_slopes;

  for (j in 1:M)
    re[j] = tau_re[j] * z_re[j];
}
model {
  // Weakly informative Gaussian priors on B0 and B (no shrinkage)
  B0 ~ normal(0, 5);
  to_vector(B) ~ normal(0, 5);

  // Weak prior on intercept, regularized horseshoe on all q slopes (Z and X together)
  gamma0 ~ normal(0, 5);
  gamma_raw ~ std_normal();
  lambda_gamma ~ cauchy(0, 1);
  tau_gamma ~ cauchy(0, 1);
  c2_gamma ~ inv_gamma(slab_df_gamma / 2, slab_df_gamma / 2 * slab_scale_gamma^2);

  // Inverse-Wishart with nu = 6 = d + 2 (d = 4), scale matrix from the empirical covariance of Z
  L_Sigma ~ inv_wishart_cholesky(6, L0_Sigma);

  // prior on random intercepts: half-Cauchy(0,1) on the scales (lower bound),
  // standard normal on the standardized effects
  tau_re ~ cauchy(0, 1);
  to_vector(z_re) ~ std_normal();

  {
    matrix[N, 4] mu = rep_matrix(B0', N) + X * B;
    vector[N] eta = W_tilde * gamma;

    // add random intercepts to the mean of Z (components 1-4) or to the logit of Y (component 5)
    for (j in 1:M) {
      if (re_idx[j] <= 4)
        mu[:, re_idx[j]] += to_vector(re[j]);
      else
        eta += to_vector(re[j]);
    }

    // Likelihood Z | X
    for (i in 1:N)
      Z[i]' ~ multi_normal_cholesky(mu[i]', L_Sigma);
    // Likelihood Y | Z, X with the OBSERVED Z
    Y ~ bernoulli_logit(eta);
  }
}
generated quantities {
  matrix[4, 4] Sigma = multiply_lower_tri_self_transpose(L_Sigma);  // covariance of Z | X, random intercepts excluded
  vector[N] log_lik_Z;                // pointwise log-likelihood of Z, random intercepts integrated out
  matrix[N, 4] Z_rep;                 // posterior predictive replicate of Z given X (new random intercepts)
  vector[N] Y_prob;                   // probability of HFpEF computed with Z_rep and a new random intercept
  array[N] int<lower=0, upper=1> Y_rep;  // replicate of Y computed with Z_rep
  vector[N] log_lik_Y;                // uses Z_rep: noisy approximation of log p(Y | X), not used for model comparison
  vector[N] log_lik_Y_cond;           // log p(Y | observed Z, X), random intercept on Y integrated out
  vector[N] log_lik_YZ;   // log_lik_Z + log_lik_Y_cond (used for joint LOO)
  {
    matrix[N, 4] mu = rep_matrix(B0', N) + X * B;
    vector[N] eta_obs = W_tilde * gamma;

    // marginal covariance of Z: Sigma + diag(tau_re^2) for components with a random intercept
    vector[4] sd_re_Z = rep_vector(0.0, 4);
    real sd_re_Y = 0.0;
    matrix[4, 4] L_Z = L_Sigma;

    for (j in 1:M) {
      if (re_idx[j] <= 4)
        sd_re_Z[re_idx[j]] = tau_re[j];
      else
        sd_re_Y = tau_re[j];
    }
    if (M > 0 && sum(sd_re_Z) > 0)
      L_Z = cholesky_decompose(Sigma + diag_matrix(square(sd_re_Z)));

    for (i in 1:N) {
      vector[4] b_Z = rep_vector(0.0, 4);
      real b_Y = 0.0;
      row_vector[1 + q] w_rep;
      real eta_rep;

      // marginal log-likelihoods (random intercepts integrated out)
      log_lik_Z[i] = multi_normal_cholesky_lpdf(Z[i]' | mu[i]', L_Z);
      log_lik_Y_cond[i] = bern_logit_marg_lpmf(Y[i] | eta_obs[i], sd_re_Y, x_q);
      log_lik_YZ[i] = log_lik_Z[i] + log_lik_Y_cond[i];

      // predictive replicate with new random intercepts b
      for (j in 1:M) {
        if (re_idx[j] <= 4)
          b_Z[re_idx[j]] = normal_rng(0, tau_re[j]);
        else
          b_Y = normal_rng(0, tau_re[j]);
      }

      Z_rep[i] = multi_normal_cholesky_rng(mu[i]' + b_Z, L_Sigma)';

      w_rep[1] = 1.0;
      w_rep[2:5] = Z_rep[i];
      w_rep[6:(5 + p)] = X[i];

      real eta = w_rep * gamma;
      // observed Y with eta computed from Z_rep, b_Y integrated out
      log_lik_Y[i] = bern_logit_marg_lpmf(Y[i] | eta, sd_re_Y, x_q);

      eta_rep = eta + b_Y;
      Y_prob[i] = inv_logit(eta_rep);
      Y_rep[i] = bernoulli_logit_rng(eta_rep);
    }
  }
}