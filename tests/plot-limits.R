library(pequod)

two_way <- simpleSlope(lmres(mpg ~ wt * hp, data = mtcars,
                            centered = c("wt", "hp")),
                       pred = "wt", mod1 = "hp")
three_way <- simpleSlope(lmres(mpg ~ wt * hp * qsec, data = mtcars,
                              centered = c("wt", "hp", "qsec")),
                         pred = "wt", mod1 = "hp", mod2 = "qsec")

check_plot_axes <- function(slopes) {
    # Automatic ranges come from both endpoints of all simple slopes.
    automatic_x <- range(c(slopes$X_1L, slopes$X_1H))
    automatic_y <- range(slopes$Points)
    # Wider ranges keep every endpoint visible while exercising explicit limits.
    requested_x <- automatic_x + c(-1, 1) * diff(automatic_x)
    requested_y <- automatic_y + c(-1, 1) * diff(automatic_y)
    baseline <- ggplot2::ggplot_build(PlotSlope(slopes))

    cases <- expand.grid(custom_x_name = c(FALSE, TRUE),
                         custom_y_name = c(FALSE, TRUE),
                         custom_x_limits = c(FALSE, TRUE),
                         custom_y_limits = c(FALSE, TRUE))
    for (i in seq_len(nrow(cases))) {
        case <- cases[i, ]
        args <- list(object = slopes)
        if (case$custom_x_name) args$namex <- "Predictor label"
        if (case$custom_y_name) args$namey <- "Outcome label"
        if (case$custom_x_limits) args$limitx <- requested_x
        if (case$custom_y_limits) args$limity <- requested_y
        plot <- do.call(PlotSlope, args)
        stopifnot(inherits(plot, "ggplot"))
        built <- ggplot2::ggplot_build(plot)
        x_scale <- built$layout$panel_scales_x[[1]]
        y_scale <- built$layout$panel_scales_y[[1]]

        # Inspect trained scales, not panel ranges (which include expansion).
        expected_x <- if (case$custom_x_limits) requested_x else automatic_x
        expected_y <- if (case$custom_y_limits) requested_y else automatic_y
        stopifnot(
            isTRUE(all.equal(x_scale$get_limits(), expected_x)),
            isTRUE(all.equal(y_scale$get_limits(), expected_y)),
            identical(x_scale$name,
                      if (case$custom_x_name) "Predictor label" else slopes$nomX),
            identical(y_scale$name,
                      if (case$custom_y_name) "Outcome label" else slopes$nomY),
            # Axis settings must not change the plotted slopes or points.
            isTRUE(all.equal(built$data, baseline$data))
        )
    }
}

check_plot_axes(two_way)
check_plot_axes(three_way)
