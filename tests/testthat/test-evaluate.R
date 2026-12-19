test_that("tracking records actual batches in order without probes", {
  calls <- 0L
  f <- function(x, y, stage) {
    calls <<- calls + 1L
    x + stage * y
  }
  e <- make_evaluator(f, "xy", TRUE, stage = 10)
  expect_identical(nrow(e$log()), 0L)
  expect_identical(e$eval(c(1, 3), c(2, 4), "seed", 2L), c(21, 43))
  expect_identical(e$eval(5, 6, "refine", NA_integer_), 65)
  expect_identical(calls, 2L)
  expect_identical(e$log(), data.frame(
    order = 1:3, batch = c(1L, 1L, 2L),
    x = c(1, 3, 5), y = c(2, 4, 6), value = c(21, 43, 65),
    stage = c("seed", "seed", "refine"), depth = c(2L, 2L, NA_integer_)
  ))
})

test_that("point and scalar calls have one batch per location", {
  point <- function(v, i) v[1] + i * v[2]
  scalar <- function(x, y, i) if (x > 0) x + i * y else 0
  for (input in c("point", "scalar")) {
    f <- if (input == "point") point else scalar
    e <- make_evaluator(f = f, input = input, track = TRUE, i = 2)
    expect_identical(e$eval(1:2, 2:3, "seed", 1L), c(5, 8))
    expect_identical(e$eval(3, 4, "trace", 2L), 11)
    expect_identical(e$log()$batch, 1:3)
  }
})

test_that("logical and constant functions produce unadorned doubles", {
  e <- make_evaluator(function(x, y) 2L, "xy", FALSE)
  expect_identical(e$eval(1:2, 2:3, "seed", 0L), c(2, 2))
  expect_null(e$log())
  f <- function(d) with(d, c(a = x[1] > y[1], b = x[2] > y[2]))
  e <- make_evaluator(f, "data.frame", FALSE)
  expect_identical(e$eval(1:2, 2:1, "seed", 0L), c(0, 1))
})

test_that("masking infinities retains the original log", {
  raw <- c(NA_real_, NaN, -Inf, Inf)
  e <- make_evaluator(function(x, y) raw, "xy", TRUE)
  z <- e$eval(1:4, 1:4, "grid", NA_integer_)
  expect_identical(z, c(NA_real_, NaN, NA_real_, NA_real_))
  expect_identical(e$log()$value, raw)
})

test_that("malformed responses are rejected at the callback", {
  e <- make_evaluator(function(x, y) "no", "xy", FALSE)
  expect_error(e$eval(1, 2, "seed", 2L), "numeric or logical")
  e <- make_evaluator(function(x, y) 1:2, "xy", FALSE)
  expect_error(e$eval(1:3, 1:3, "seed", 2L), "1 or 3 values")
  e <- make_evaluator(identity, "point", FALSE)
  expect_error(e$eval(1, 2, "seed", 2L), "1 value")
})
