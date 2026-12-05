# src/utils.R
# Shared helpers: validation log (PASS/FAIL with expected values), step timing, safe execution.

.val <- new.env()

start_validation <- function(file) {
  .val$file <- file; .val$n_pass <- 0; .val$n_fail <- 0
  writeLines(c(paste("Validation log:", basename(file)),
               paste("Run at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ""), file)
}

log_line <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  if (!is.null(.val$file)) cat(txt, "\n", file = .val$file, append = TRUE)
}

log_print <- function(x) log_line(paste(capture.output(print(x)), collapse = "\n"))

check <- function(label, observed, expected, pass) {
  pass <- isTRUE(all(pass))
  if (pass) .val$n_pass <- .val$n_pass + 1 else .val$n_fail <- .val$n_fail + 1
  obs <- if (length(observed) == 0) "none" else paste(head(observed, 10), collapse = ", ")
  log_line(sprintf("[%s] %s | observed: %s | expected: %s",
                   if (pass) "PASS" else "FAIL", label, obs, expected))
  invisible(pass)
}

step <- function(title, code) {
  log_line("\n==== ", title, " ====")
  t0 <- Sys.time()
  out <- tryCatch(code, error = function(e) {
    check(paste(title, "- runs without error"), conditionMessage(e), "no error", FALSE)
    NULL
  })
  log_line(sprintf("(%s: %.1f s)", title, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  invisible(out)
}

end_validation <- function() {
  log_line(sprintf("\nSUMMARY: %d PASS, %d FAIL", .val$n_pass, .val$n_fail))
}