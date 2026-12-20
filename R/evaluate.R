# Adapt the supplied calling convention without probing f. Each callback
# receives only cache misses, in the order chosen by the sampler.
make_evaluator <- function(f, input, track, ...) {
  if (!is.function(f)) stop("`f` must be a function.", call. = FALSE)
  pointwise <- input %in% c("point", "scalar")
  batches <- list()

  evaluate <- function(x, y, stage, depth) {
    value <- switch(input,
      xy = sample_xy(f(x, y, ...), length(x)),
      data.frame = sample_values(f(data.frame(x = x, y = y), ...), length(x)),
      point = vapply(seq_along(x), function(i) {
        sample_values(f(c(x[i], y[i]), ...), 1L)
      }, numeric(1)),
      scalar = vapply(seq_along(x), function(i) {
        sample_values(f(x[i], y[i], ...), 1L)
      }, numeric(1))
    )

    # Keep the raw result for the log, including infinite values. Only the
    # contour engine sees these as missing samples.
    if (track) {
      batches[[length(batches) + 1L]] <<- list(
        x = x, y = y, value = value, stage = stage, depth = depth
      )
    }
    infinite <- is.infinite(value)
    if (any(infinite)) value[infinite] <- NA_real_
    value
  }

  # Materialize the columns just once, instead of appending data frames
  # while following a contour one cell at a time.
  log <- function() {
    if (!track) return(NULL)
    sizes <- vapply(batches, function(b) length(b$x), integer(1))
    column <- function(name) unlist(lapply(batches, "[[", name), use.names = FALSE)
    order <- seq_len(sum(sizes))
    data.frame(
      order = order,
      batch = if (pointwise) order else rep.int(seq_along(sizes), sizes),
      x = as.double(column("x")),
      y = as.double(column("y")),
      value = as.double(column("value")),
      stage = rep.int(as.character(column("stage")), sizes),
      depth = rep.int(as.integer(column("depth")), sizes)
    )
  }

  list(eval = evaluate, log = log)
}

# Force the result inside the handler so we never need a trial call to f.
sample_xy <- function(value, n) {
  if (n == 1L) return(sample_values(value, n))
  hint <- '\nFor one point at a time, use `input = "scalar"`.'
  withCallingHandlers(
    sample_values(value, n, hint),
    simpleError = function(e) {
      msg <- conditionMessage(e)
      if (msg == gettext("the condition has length > 1", domain = "R") ||
          grepl("length = [0-9]+.*logical\\(1\\)", msg)) {
        e$message <- paste0(msg, hint)
        stop(e)
      }
    }
  )
}

sample_values <- function(value, n, hint = "") {
  if (!is.numeric(value) && !is.logical(value)) {
    stop("`f` must return numeric or logical values.", call. = FALSE)
  }
  if (length(value) == n) return(as.double(value))
  if (length(value) == 1L) return(rep.int(as.double(value), n))
  expected <- if (n == 1L) "1 value" else paste("1 or", n, "values")
  stop("`f` must return ", expected, ", got ", length(value), ".", hint,
       call. = FALSE)
}
