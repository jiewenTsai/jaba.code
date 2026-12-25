test_that("jaba.code cond_rules/cond_code/cond_fit support cavi and cvb and match jaba::cond_cavi()", {
  set.seed(505)
  N <- 40L; J <- 5L
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  th <- rnorm(N)
  b_true <- seq(-1, 1, length.out = J)
  y <- rbinom(N * J, 1L, plogis(th[person] - b_true[item]))

  m <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- jaba::cond_model(m, list(N = N, J = J, person = person, item = item, y = y))
  g <- cond_messages(cm)

  # 1. CAVI rules + visualization + generated code execution
  r_cavi <- cond_rules(g, "cavi")
  expect_true(all(r_cavi$nodes$act[r_cavi$nodes$node != "(augment)"] == "cavi"))
  mm <- jaba::cond_mermaid(r_cavi)
  expect_true(grepl("cavi", mm))
  code_c <- cond_code(r_cavi)
  expect_s3_class(code_c, "jaba_cond_code")
  fit_c <- jaba::cond_fit(r_cavi, n_iter = 200)
  ref_c <- jaba::cond_cavi(cm, collapse = FALSE, tol = 1e-8)
  expect_true(fit_c$converged)
  expect_equal(as.numeric(fit_c$means$b), as.numeric(ref_c$means$b), tolerance = 1e-3)
  expect_equal(as.numeric(fit_c$sds$b), as.numeric(ref_c$sds$b), tolerance = 1e-3)

  # 2. CVB rules + visualization + generated code execution
  r_cvb <- cond_rules(g, "cvb")
  expect_identical(r_cvb$nodes$act[r_cvb$nodes$node == "theta"], "sum out")
  expect_identical(r_cvb$nodes$act[r_cvb$nodes$node == "b"], "cavi")
  fit_v <- jaba::cond_fit(r_cvb, n_iter = 200)
  ref_v <- jaba::cond_cavi(cm, collapse = TRUE, n_nodes = 11, tol = 1e-8)
  expect_true(fit_v$converged)
  expect_equal(as.numeric(fit_v$means$b), as.numeric(ref_v$means$b), tolerance = 1e-3)
  expect_equal(as.numeric(fit_v$sds$b), as.numeric(ref_v$sds$b), tolerance = 1e-3)
})
