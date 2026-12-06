library(pequod)

check_probe_plot <- function(slopes, expected_lines, labels = "default") {
    plot <- PlotSlope(slopes, namemod = labels)
    built <- ggplot2::ggplot_build(plot)
    segments <- built$data[[1L]]
    start <- built$data[[2L]]
    end <- built$data[[3L]]
    expected_labels <- if (identical(labels, "default")) rownames(slopes$Points) else labels
    aesthetic <- if (expected_lines <= 6L) "shape" else "colour"
    scale <- built$plot$scales$get_scales(aesthetic)
    stopifnot(nrow(segments) == expected_lines, nrow(start) == expected_lines,
              nrow(end) == expected_lines,
              identical(start[[aesthetic]], end[[aesthetic]]), !anyNA(start[[aesthetic]]),
              length(unique(start[[aesthetic]])) == expected_lines,
              identical(as.character(scale$get_labels()), expected_labels),
              isTRUE(all.equal(start$y, unname(slopes$Points[, 1L]))),
              isTRUE(all.equal(end$y, unname(slopes$Points[, 2L]))),
              isTRUE(all.equal((segments$yend - segments$y) / (segments$xend - segments$x),
                               unname(slopes$simple_slope[, 1L]))))
    if (expected_lines > 6L) stopifnot(identical(segments$colour, start$colour))
}

fit2 <- lm(mpg ~ wt * hp, data = mtcars)
one <- simpleSlope(fit2, "wt", "hp", mod1_sd = 0)
five <- simpleSlope(fit2, "wt", "hp", mod1_sd = -2:2)
many <- simpleSlope(fit2, "wt", "hp", mod1_sd = seq(-2, 2, length.out = 11))
check_probe_plot(one, 1L, "At the mean")
check_probe_plot(five, 5L)
check_probe_plot(many, 11L)
stopifnot(inherits(try(PlotSlope(five, namemod = "One label"), silent = TRUE), "try-error"))

fit3 <- lm(mpg ~ wt * hp * qsec, data = mtcars)
check_probe_plot(simpleSlope(fit3, "wt", "hp", "qsec", mod1_sd = -0.5, mod2_sd = 0.1), 1L)
check_probe_plot(simpleSlope(fit3, "wt", "hp", "qsec", mod1_sd = c(-1.5, 0), mod2_sd = 0.1), 2L)
