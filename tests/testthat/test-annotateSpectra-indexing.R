test_that("score matrix maximum maps to exp/ref indices", {
  score <- matrix(
    c(0.1, 0.3, 0.9, 0.4, 0.2, 0.8),
    nrow = 2L,
    ncol = 3L
  )
  pos <- which.max(score)
  exp_i <- (pos - 1L) %% nrow(score) + 1L
  ref_i <- (pos - 1L) %/% nrow(score) + 1L
  expect_equal(score[exp_i, ref_i], max(score))
  expect_equal(ref_i, ceiling(pos / nrow(score)))
})