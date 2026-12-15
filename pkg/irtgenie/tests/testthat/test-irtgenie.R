test_that("grm_item_info matches mirt::iteminfo to machine precision", {
  skip_if_not_installed("mirt")
  skip_if_not_installed("psych")
  data("bfi", package = "psych")
  bfi_a <- bfi[, 1:5]
  bfi_a[, 1] <- 7 - bfi_a[, 1]
  mod <- mirt::mirt(bfi_a, 1, itemtype = "graded", verbose = FALSE)
  cf <- mirt::coef(mod, IRTpars = TRUE, simplify = TRUE)$items
  theta_grid <- seq(-3, 3, by = 0.1)
  for (j in 1:5) {
    extr <- mirt::extract.item(mod, j)
    info_mirt <- as.numeric(mirt::iteminfo(extr, matrix(theta_grid, ncol = 1)))
    info_pkg <- grm_item_info(cf[j, "a"], cf[j, 2:ncol(cf)], theta_grid)
    expect_lt(max(abs(info_mirt - info_pkg)), 1e-12)
  }
})

test_that("fit_insilico_irt and predict_insilico_irt guarantee positive a and monotonic thresholds", {
  set.seed(123)
  X <- matrix(rnorm(40 * 8), nrow = 40, ncol = 8)
  a_emp <- runif(40, 0.8, 2.5)
  b_mat <- t(sapply(rnorm(40, 0, 0.8), function(m) m + c(-1.5, -0.5, 0.5, 1.5)))
  fit <- fit_insilico_irt(X[1:30, ], a_emp[1:30], b_mat[1:30, ], nfolds = 5)
  pr <- predict_insilico_irt(fit, X[31:40, ], theta_grid = seq(-3, 3, by = 0.2))
  expect_true(all(pr$a_hat > 0))
  expect_true(all(apply(pr$b_mat_hat, 1, function(r) all(diff(r) > 0))))
  expect_equal(dim(pr$info_mat_hat), c(10, 31))
})

test_that("irt_genie_select_subscale enforces quota, stability, and UVA wTO conflict graph", {
  theta <- seq(-3, 3, by = 0.2)
  a <- c(2.0, 2.1, 1.9, 1.7, 1.8)
  b <- t(sapply(c(-1.5, -1.4, 0.0, 1.4, 0.5), function(m) m + c(-1.2, -0.4, 0.4, 1.2)))
  info_mat <- grm_info_matrix(a, b, theta)
  wto <- matrix(0, 5, 5)
  wto[1, 2] <- wto[2, 1] <- 0.35
  stab <- c(0.95, 0.95, 0.90, 0.95, 0.40) # item 5 unstable
  sol <- irt_genie_select_subscale(
    info_mat = info_mat,
    target_k = 3L,
    wto_mat = wto,
    wto_cutoff = 0.20,
    stability_vec = stab,
    stability_cutoff = 0.75,
    theta_grid = theta
  )
  expect_equal(sol$status, 0L)
  expect_equal(length(sol$selected_idx), 3L)
  expect_false(1 %in% sol$selected_idx && 2 %in% sol$selected_idx)
  expect_false(5 %in% sol$selected_idx)
})

test_that("lexical cues, VIF, and stratified prompts behave as expected", {
  cues <- extract_lexical_intensity_cues(c(
    "I always strive to help others.",
    "I sometimes feel slightly anxious about deadlines.",
    "I thrive in large, energetic social gatherings.",
    "I occasionally read philosophical books."
  ))
  expect_equal(nrow(cues), 4L)
  expect_gt(cues$high_freq_quant[1], 0)
  expect_gt(cues$mild_hedging_quant[2], 0)
  v <- compute_vif(cues[, 1:4])
  expect_true(all(is.finite(v)))
  pr <- build_continuum_stratified_prompt("Extraversion", c("friendly", "energetic"), items_per_tier = 6L)
  expect_equal(names(pr), c("low_theta", "mid_theta", "high_theta"))
})

test_that("block-weighted ridge cue_cols and within-subscale SD restoration behave as expected", {
  set.seed(99)
  X <- matrix(rnorm(40 * 24), nrow = 40, ncol = 24)
  a_emp <- runif(40, 1.0, 2.5)
  b_mat <- t(sapply(rnorm(40, 0, 0.7), function(m) m + c(-1.2, -0.4, 0.4, 1.2)))
  fit_bw <- fit_insilico_irt(
    X[1:30, ], a_emp[1:30], b_mat[1:30, ],
    nfolds = 5, cue_cols = 1:3, cue_penalty = 0.08
  )
  subs <- rep(c("A", "B"), each = 5L)
  pr_sd <- predict_insilico_irt(
    fit_bw, X[31:40, ], theta_grid = seq(-3, 3, by = 0.2),
    subscale_vec = subs, target_within_sd = 0.60
  )
  expect_true(all(pr_sd$a_hat > 0))
  expect_true(all(apply(pr_sd$b_mat_hat, 1, function(r) all(diff(r) > 0))))
  expect_gt(stats::sd(pr_sd$b_mean_hat[1:5]), 0.1)
})

test_that("compute_embedding_network_features handles integer boot_iter/seed and errors on bootEGA failure", {
  skip_if_not_installed("EGAnet")
  set.seed(101)
  D <- 120L
  f1 <- rnorm(D)
  f2 <- rnorm(D)
  emb <- cbind(
    replicate(6L, f1 + rnorm(D, sd = 0.6)),
    replicate(6L, f2 + rnorm(D, sd = 0.6))
  )
  colnames(emb) <- paste0("Item_", seq_len(ncol(emb)))
  res <- compute_embedding_network_features(
    emb_matrix = emb,
    ega_model = "TMFG",
    uva_cutoff = 0.20,
    boot_iter = 10L,
    seed = 42L
  )
  expect_equal(names(res$stability), colnames(emb))
  expect_true(all(is.finite(res$stability)))
  expect_true(all(res$stability >= 0 & res$stability <= 1))

  expect_error(
    compute_embedding_network_features(
      emb_matrix = emb,
      ega_model = "TMFG",
      boot_iter = -5L,
      seed = 42L
    ),
    "boot_iter"
  )
  expect_error(
    compute_embedding_network_features(
      emb_matrix = emb,
      ega_model = "NOT_A_MODEL",
      boot_iter = 5L,
      seed = 42L
    )
  )
})
