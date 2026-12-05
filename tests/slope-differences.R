library(pequod)

check_slope_differences <- function(data, centered = "none", coded = "none") {
    reference_data <- data
    if (!identical(centered, "none")) {
        for (name in centered) {
            reference_data[[name]] <- data[[name]] - mean(data[[name]])
        }
    }
    reference <- lm(y ~ x * z * w, data = reference_data)
    fit <- lmres(y ~ x * z * w, data = data, centered = centered)
    result <- simpleSlope(fit, pred = "x", mod1 = "z", mod2 = "w", coded = coded)

    levels_at <- function(name) {
        values <- reference_data[[name]]
        if (name %in% coded) range(values) else mean(values) + c(-1, 1) * sd(values)
    }
    # pequod reports slopes in LL, LH, HL, HH order. A unit change in x
    # gives an independent slope contrast directly from the lm design.
    lower <- data.frame(x = 0, z = rep(levels_at("z"), each = 2),
                        w = rep(levels_at("w"), times = 2))
    upper <- lower
    upper$x <- 1
    model_terms <- delete.response(terms(reference))
    slopes <- model.matrix(model_terms, upper) - model.matrix(model_terms, lower)
    pairs <- rbind(c(4, 3), c(4, 2), c(4, 1), c(3, 1), c(3, 2), c(2, 1))
    contrasts <- slopes[pairs[, 1], , drop = FALSE] -
                 slopes[pairs[, 2], , drop = FALSE]

    estimates <- drop(contrasts %*% coef(reference))
    standard_errors <- sqrt(diag(contrasts %*% vcov(reference) %*% t(contrasts)))
    expected_t <- estimates / standard_errors
    expected_p <- 2 * pt(-abs(expected_t), df = df.residual(reference))
    expected <- cbind(expected_t, expected_p, p.adjust(expected_p, method = "bonferroni"))
    stopifnot(isTRUE(all.equal(unname(result$delta_slope), unname(expected),
                              tolerance = 1e-9)))

    # Individual slopes and their standard errors must also remain consistent
    # with the same ordinary-product model. Residual centering is separate work.
    expected_slopes <- cbind(drop(slopes %*% coef(reference)),
                            sqrt(diag(slopes %*% vcov(reference) %*% t(slopes))))
    stopifnot(isTRUE(all.equal(unname(result$simple_slope[, 1:2]),
                              unname(expected_slopes), tolerance = 1e-9)))
    result$delta_slope
}

data <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$hp, w = mtcars$qsec)
# Raw data exercise positive low values; mean centering makes them negative.
raw <- check_slope_differences(data)
centered <- check_slope_differences(data, centered = c("x", "z", "w"))

# Standardized moderators have low values of -1, so a positive covariance
# multiplier in the general formula becomes negative after substitution.
standardized_data <- data
standardized_data[c("x", "z", "w")] <- lapply(data[c("x", "z", "w")],
                                               function(x) as.numeric(scale(x)))
standardized <- check_slope_differences(standardized_data)
stopifnot(isTRUE(all.equal(unname(raw), unname(centered), tolerance = 1e-9)),
          isTRUE(all.equal(unname(raw), unname(standardized), tolerance = 1e-9)))

# Coded moderators use their actual min/max values, including nonzero lows
# of opposite signs, rather than mean +/- SD.
coded_data <- data
coded_data$z <- ifelse(mtcars$am == 0, -1, 1)
coded_data$w <- ifelse(mtcars$vs == 0, 1, 2)
invisible(check_slope_differences(coded_data, coded = c("z", "w")))
