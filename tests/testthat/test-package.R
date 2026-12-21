test_that("the package namespace loads", {
  expect_true(requireNamespace("neplanner", quietly = TRUE))
})
