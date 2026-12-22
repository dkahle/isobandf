test_that("a mask touching the exterior at one point gives two simple grid rings", {
  # No sample equals either level. The outside and the hole meet at (1, 1).
  # A single pinched ring would have the right area but fail polygon validation.
  f <- function(x, y) ifelse(x == y & x %in% c(0, 2), NA_real_, 1)
  b <- isobands_f(f, c(0, 4), c(0, 4), -Inf, Inf, method = "grid", n = 5)
  expect_equal(sort(unname(signed_ring_areas(b[[1]]))), c(-4, 15))
})
