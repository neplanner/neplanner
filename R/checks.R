# Internal input checks shared by the exported functions.
# Each check stops with a message that names the argument and says what is
# allowed, so users can fix the call without reading the source.

check_numeric <- function(x, name) {
  if (!is.numeric(x) || length(x) == 0 || anyNA(x)) {
    stop(sprintf("`%s` must be a non-empty numeric vector without missing values.", name),
         call. = FALSE)
  }
  invisible(x)
}

check_positive <- function(x, name, allow_inf = TRUE) {
  check_numeric(x, name)
  if (any(x <= 0) || (!allow_inf && any(is.infinite(x)))) {
    what <- if (allow_inf) "greater than 0 (Inf is allowed)" else "greater than 0 and finite"
    stop(sprintf("`%s` must be %s.", name, what), call. = FALSE)
  }
  invisible(x)
}

check_sample_size <- function(s, name = "s") {
  check_numeric(s, name)
  if (any(!is.finite(s)) || any(s < 2)) {
    stop(sprintf("`%s` (individuals sampled) must be finite and at least 2.", name),
         call. = FALSE)
  }
  invisible(s)
}

check_unit_interval <- function(x, name, lower_open = FALSE, upper_open = TRUE) {
  check_numeric(x, name)
  below <- if (lower_open) x <= 0 else x < 0
  above <- if (upper_open) x >= 1 else x > 1
  if (any(below | above)) {
    stop(sprintf("`%s` must be in %s0, 1%s.", name,
                 if (lower_open) "(" else "[", if (upper_open) ")" else "]"),
         call. = FALSE)
  }
  invisible(x)
}

# Arguments must have length 1 or a common length, so recycling never
# silently pairs mismatched vectors.
check_lengths <- function(...) {
  args <- list(...)
  n <- vapply(args, length, integer(1))
  common <- max(n)
  if (any(n != 1 & n != common)) {
    stop(sprintf("Arguments %s must each have length 1 or a common length (got lengths %s).",
                 paste0("`", names(args), "`", collapse = ", "),
                 paste(n, collapse = ", ")),
         call. = FALSE)
  }
  invisible(common)
}
