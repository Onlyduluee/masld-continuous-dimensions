# Minimal reproducible analysis code for:
# "Continuous clinical dimensions of MASLD and their associations with liver
# stiffness and cardiovascular outcomes: a multi-cohort study"
#
# Contains only methodology and aggregate-parameter projection (no individual data).
# Packages: jsonlite, DDRTree, mgcv, survival, sandwich, lmtest, survey

VARS <- c("bmi", "tg", "alt", "hdl", "glu", "ldl", "ggt", "plt", "ast", "dbp", "sbp")

# 1. Derivation: rank-normal transform, age/sex residualisation, 2D DDRTree & frozen GAMs
derive_dimensions <- function(df, ncenter = 150L, seed = 42L) {
  stopifnot(all(c(VARS, "age", "female") %in% names(df)))
  n <- nrow(df)
  pre <- lapply(VARS, function(v) {
    x <- df[[v]]
    z <- qnorm((rank(x, ties.method = "average") - 0.5) / n)
    fit <- lm(z ~ age + female, data = data.frame(z = z, age = df$age, female = df$female))
    list(sorted_x = sort(x), min_x = min(x), max_x = max(x), lm_fit = fit, resid = resid(fit))
  })
  names(pre) <- VARS
  X <- do.call(rbind, lapply(pre, `[[`, "resid"))

  set.seed(seed)
  tree <- DDRTree::DDRTree(X, dimensions = 2L, ncenter = ncenter)
  Z <- as.data.frame(t(tree$Z))
  names(Z) <- c("Dim1", "Dim2")
  center <- colMeans(Z)
  scale_sd <- vapply(Z, sd, numeric(1))

  dat <- as.data.frame(t(X))
  names(dat) <- paste0("r_", VARS)
  f_rhs <- paste(sprintf("s(r_%s, k = 10)", VARS), collapse = " + ")
  gam1 <- mgcv::gam(reformulate(f_rhs, "Dim1"), data = cbind(dat, Dim1 = Z$Dim1), method = "REML")
  gam2 <- mgcv::gam(reformulate(f_rhs, "Dim2"), data = cbind(dat, Dim2 = Z$Dim2), method = "REML")

  list(
    coords = data.frame(H = -(Z$Dim1 - center[1]) / scale_sd[1], C = (Z$Dim2 - center[2]) / scale_sd[2]),
    center = center, scale = scale_sd, pre = pre, gam1 = gam1, gam2 = gam2
  )
}

# 2. Frozen projection using public aggregate parameters (no refitting)
project_from_atlas <- function(df, atlas_json = "aggregate_atlas_data.json") {
  atlas <- jsonlite::fromJSON(atlas_json, simplifyVector = TRUE)
  meta <- atlas$meta
  grid <- seq(meta$r_grid_min, meta$r_grid_max, by = meta$r_grid_step)
  d1 <- rep(meta$int_d1, nrow(df))
  d2 <- rep(meta$int_d2, nrow(df))
  outside <- integer(nrow(df))

  for (v in meta$vars) {
    p <- atlas$projection[[v]]
    xv <- as.numeric(df[[v]])
    outside <- outside + as.integer(xv < p$min_x | xv > p$max_x)
    k <- findInterval(xv, p$values)
    iv <- ifelse(k == 0L, 1L, ifelse(k >= length(p$values), p$n_train - 1L, p$cum_counts[pmax(k, 1L)]))
    prob <- pmin(pmax((iv - 0.5) / p$n_train, 1 / (2 * p$n_train)), 1 - 1 / (2 * p$n_train))
    rv <- qnorm(prob) - (p$lm$intercept + p$lm$age * df$age + p$lm$female * df$female)
    d1 <- d1 + approx(grid, p$gam_d1, xout = rv, rule = 2)$y
    d2 <- d2 + approx(grid, p$gam_d2, xout = rv, rule = 2)$y
  }
  data.frame(
    H = -((d1 - meta$center[1]) / meta$scale[1]),
    C =  ((d2 - meta$center[2]) / meta$scale[2]),
    outside = outside
  )
}

# 3. Direct H, C and H/C contrast from any mutually adjusted regression model
hc_contrast <- function(fit, vcov_mat = vcov(fit), df_resid = Inf) {
  b <- coef(fit)[c("H", "C")]
  V <- vcov_mat[c("H", "C"), c("H", "C")]
  L <- rbind(H = c(1, 0), C = c(0, 1), H_vs_C = c(1, -1))
  crit <- if (is.finite(df_resid)) qt(0.975, df_resid) else qnorm(0.975)
  do.call(rbind, lapply(rownames(L), function(nm) {
    w <- L[nm, ]; est <- sum(w * b); se <- sqrt(drop(w %*% V %*% w))
    p <- if (is.finite(df_resid)) 2 * pt(-abs(est / se), df_resid) else 2 * pnorm(-abs(est / se))
    data.frame(term = nm, ratio = exp(est), lower = exp(est - crit * se), upper = exp(est + crit * se), p = p)
  }))
}

# 4. Cohort outcome models (China follow-up FIB-4/IHD & US NHANES survey models)
fit_china_models <- function(df) {
  # Baseline-adjusted follow-up log FIB-4 (or AST/ALT) with HC3 robust SEs
  m_fib4 <- lm(log(fib4_fu) ~ H + C + log(fib4_base) + fu_years + age + female, data = df)
  # Mutually adjusted Cox model for incident IHD / composite cardiac events
  m_ihd  <- survival::coxph(survival::Surv(time_yr, event_ihd) ~ H + C + age + female, data = df)
  list(
    fib4 = hc_contrast(m_fib4, sandwich::vcovHC(m_fib4, type = "HC3"), df.residual(m_fib4)),
    ihd  = hc_contrast(m_ihd)
  )
}

fit_nhanes_models <- function(design_curr, design_iii, design_iii_mort) {
  m_lsm_base <- survey::svyglm(logLSM ~ H + C + age10 + female + period, design_curr)
  m_lsm_adj  <- survey::svyglm(logLSM ~ H + C + age10 + female + period + bmi + cap, design_curr)
  m_lsm8_adj <- survey::svyglm(lsm_ge8 ~ H + C + age10 + female + period + bmi + cap, design_curr, family = quasibinomial())
  m_steat    <- survey::svyolr(steatosis_grade ~ H + C + age10 + female, design_iii, method = "logistic")
  m_heart    <- survey::svycoxph(survival::Surv(time_yr, heart_death) ~ H + C + age10 + female, design = design_iii_mort)
  list(
    lsm_base  = hc_contrast(m_lsm_base, df_resid = m_lsm_base$df.residual),
    lsm_adj   = hc_contrast(m_lsm_adj,  df_resid = m_lsm_adj$df.residual),
    lsm8_adj  = hc_contrast(m_lsm8_adj, df_resid = m_lsm8_adj$df.residual),
    steatosis = hc_contrast(m_steat,    df_resid = survey::degf(design_iii) - 4),
    heart_dth = hc_contrast(m_heart,    df_resid = survey::degf(design_iii_mort) - 4)
  )
}

# 5. Stratified jackknife paired liver-cardiac test & intersection-union directional test
paired_directional_test <- function(design_full, domain_expr, liver_var, cardiac_var, covs) {
  repdes <- subset(survey::as.svrepdesign(design_full, type = "JKn", mse = TRUE), eval(domain_expr))
  theta <- function(w, data) {
    X <- model.matrix(reformulate(covs), data)
    d_diff <- function(y) {
      b <- glm.fit(X, data[[y]], weights = w / mean(w), family = quasibinomial())$coefficients
      unname(b["H"] - b["C"])
    }
    c(liver = d_diff(liver_var), cardiac = d_diff(cardiac_var))
  }
  r <- survey::withReplicates(repdes, theta)
  D <- as.numeric(coef(r)); V <- vcov(r); df <- survey::degf(repdes) - length(covs)
  diff_est <- D[1] - D[2]; se <- sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2])
  p_iut <- max(pt(-D[1] / sqrt(V[1, 1]), df), pt(D[2] / sqrt(V[2, 2]), df))
  data.frame(
    liver_hc = exp(D[1]), cardiac_hc = exp(D[2]),
    paired_ratio = exp(diff_est),
    lower = exp(diff_est - qt(0.975, df) * se),
    upper = exp(diff_est + qt(0.975, df) * se),
    p_paired = 2 * pt(-abs(diff_est / se), df),
    p_directional_iut = p_iut
  )
}
