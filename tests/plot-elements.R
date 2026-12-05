library(pequod)

two_way <- simpleSlope(lmres(mpg ~ wt * hp, data = mtcars,
                            centered = c("wt", "hp")),
                       pred = "wt", mod1 = "hp")
three_way <- simpleSlope(lmres(mpg ~ wt * hp * qsec, data = mtcars,
                              centered = c("wt", "hp", "qsec")),
                         pred = "wt", mod1 = "hp", mod2 = "qsec")

check_plot_elements <- function(slopes, expected_count) {
    plot <- PlotSlope(slopes)
    built <- ggplot2::ggplot_build(plot)
    segments <- built$data[[1]]
    start_points <- built$data[[2]]
    end_points <- built$data[[3]]

    # One segment and two endpoints for each moderator condition.
    stopifnot(nrow(plot$data) == expected_count,
              nrow(segments) == expected_count,
              nrow(start_points) == expected_count,
              nrow(end_points) == expected_count)
    expected_start <- cbind(rep(slopes$X_1L, expected_count), slopes$Points[, 1])
    expected_end <- cbind(rep(slopes$X_1H, expected_count), slopes$Points[, 2])
    stopifnot(
        isTRUE(all.equal(unname(as.matrix(segments[c("x", "y", "xend", "yend")])),
                         unname(cbind(expected_start, expected_end)))),
        isTRUE(all.equal(unname(as.matrix(start_points[c("x", "y")])),
                         unname(expected_start))),
        isTRUE(all.equal(unname(as.matrix(end_points[c("x", "y")])),
                         unname(expected_end)))
    )

    # Both endpoints retain the same shape and their moderator's legend label.
    shape_scale <- built$plot$scales$get_scales("shape")
    stopifnot(identical(start_points$shape, end_points$shape),
              length(unique(start_points$shape)) == expected_count,
              identical(as.character(shape_scale$get_labels()),
                        rownames(slopes$simple_slope)))
}

check_plot_elements(two_way, 2L)
check_plot_elements(three_way, 4L)

# Coincident coordinates can be legitimate: keep every moderator condition.
coincident_two_way <- two_way
coincident_two_way$Points[2, ] <- coincident_two_way$Points[1, ]
check_plot_elements(coincident_two_way, 2L)
coincident_three_way <- three_way
coincident_three_way$Points[2:4, ] <-
    coincident_three_way$Points[rep(1, 3), ]
check_plot_elements(coincident_three_way, 4L)
