library(pequod)

reference <- lm(mpg ~ wt * am + vs, data = mtcars)
models <- list(reference,
               lmres(mpg ~ wt * am + vs, data = mtcars),
               lmres(mpg ~ wt * am + vs, data = mtcars, centered = "am",
                     residual_centering = TRUE))

for (fit in models) {
    # A typo in a vector must still fail when another entry is valid.
    for (coded in list("amm", c("am", "AM", "misspelled"))) {
        error <- tryCatch(simpleSlope(fit, "wt", "am", coded = coded), error = identity)
        stopifnot(inherits(error, "error"))
        message <- conditionMessage(error)
        for (text in c("Unknown", "coded", setdiff(coded, "am"))) {
            stopifnot(grepl(text, message, fixed = TRUE))
        }
    }

    slopes <- simpleSlope(fit, "wt", "am", coded = "am")
    # A valid main effect may be included in a list reused across probes.
    with_control <- simpleSlope(fit, "wt", "am", coded = c("vs", "am"))
    stopifnot(identical(slopes$simple_slope, with_control$simple_slope))

    segment <- ggplot2::ggplot_build(PlotSlope(slopes))$data[[1L]]
    stopifnot(nrow(segment) == 2L)
    start <- predict(reference, data.frame(wt = segment$x, am = 0:1, vs = 0))
    end <- predict(reference, data.frame(wt = segment$xend, am = 0:1, vs = 0))
    expected <- (end - start) / (segment$xend - segment$x)
    stopifnot(isTRUE(all.equal(segment$y, unname(start))),
              isTRUE(all.equal(segment$yend, unname(end))),
              isTRUE(all.equal(unname(slopes$simple_slope[, 1L]), unname(expected))))
}

continuous <- simpleSlope(reference, "wt", "am")
for (empty in list("none", character(), NULL)) {
    probe <- simpleSlope(reference, "wt", "am", coded = empty)
    stopifnot(identical(probe$simple_slope, continuous$simple_slope))
}
