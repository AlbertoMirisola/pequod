PlotSlope <- function(object, namemod = "default",
                      namex = "default", namey = "default",
                      limitx = "default", limity = "default") {
    condition <- xini <- yini <- xend <- yend <- NULL
    points <- object$Points
    n <- nrow(points)
    if (identical(namemod, "default")) {
        namemod <- rownames(points)
    } else if (!is.character(namemod) || length(namemod) != n || anyNA(namemod)) {
        stop("'namemod' must contain one label per plotted slope (", n,
             " required).", call. = FALSE)
    }

    if (namex == "default") namex <- object$nomX
    if (namey == "default") namey <- object$nomY
    xlimits <- if (length(limitx) == 2L) limitx else NULL
    ylimits <- if (length(limity) == 2L) limity else NULL
    legend_title <- if (object$orde == 2L) "Moderator" else "Moderators Combination"

    plot_data <- data.frame(condition = factor(seq_len(n)),
                            xini = object$X_1L, yini = unname(points[, 1L]),
                            xend = object$X_1H, yend = unname(points[, 2L]))
    p <- ggplot(plot_data, aes(x = xini, y = yini))
    # The default shape scale supplies six symbols. For larger sets, colour
    # identifies each segment and its endpoints without losing any points.
    if (n <= 6L) {
        p <- p + aes(shape = condition) +
            scale_shape(name = legend_title, labels = namemod)
    } else {
        p <- p + aes(colour = condition) +
            scale_colour_discrete(name = legend_title, labels = namemod)
    }
    p + geom_segment(aes(xend = xend, yend = yend), show.legend = FALSE) +
        geom_point(size = 3) + geom_point(aes(x = xend, y = yend), size = 3) +
        scale_x_continuous(namex, limits = xlimits) +
        scale_y_continuous(namey, limits = ylimits)
}
