library(pequod)

check_no_jn_roots <- function(data, centered = "none") {
    fit <- lmres(y ~ x * z, data = data, centered = centered)
    result <- simpleSlope(fit, pred = "x", mod1 = "z")
    summarized <- summary(result)
    stopifnot(identical(result$jn_status, "no_real_roots"),
              identical(summarized$jn_status, result$jn_status),
              identical(dim(result$conf95), c(1L, 2L)),
              identical(dimnames(result$conf95), list("z", c("lower CI", "upper CI"))),
              is.double(result$conf95), all(is.na(result$conf95)),
              !any(is.nan(result$conf95)), identical(summarized$conf95, result$conf95))

    reference_data <- data
    if (!identical(centered, "none")) {
        for (name in centered) {
            reference_data[[name]] <- data[[name]] - mean(data[[name]], na.rm = TRUE)
        }
    }
    reference <- lm(y ~ x * z, data = reference_data)
    beta <- coef(reference)[c("x", "x:z")]
    covariance <- vcov(reference)[c("x", "x:z"), c("x", "x:z")]
    # Cauchy-Schwarz bounds the squared t statistic for every moderator value.
    # This independently establishes that there is no significant region.
    maximum_t2 <- drop(t(beta) %*% solve(covariance, beta))
    stopifnot(maximum_t2 < qt(.975, df.residual(reference))^2)

    z_values <- mean(reference_data$z, na.rm = TRUE) +
                c(-1, 1) * sd(reference_data$z, na.rm = TRUE)
    expected <- t(vapply(z_values, function(z) {
        shifted <- reference_data
        shifted$z <- shifted$z - z
        summary(lm(y ~ x * z, data = shifted))$coefficients["x", ]
    }, numeric(4)))
    stopifnot(isTRUE(all.equal(unname(result$simple_slope), unname(expected), tolerance = 1e-9)),
              result$Df == df.residual(reference),
              all(is.finite(result$Points)),
              inherits(PlotSlope(result), "ggplot"))

    output <- capture.output(print(summarized))
    stopifnot(any(grepl("No real Johnson-Neyman bounds", output, fixed = TRUE)),
              any(grepl("not significant at the 0.05 level", output, fixed = TRUE)),
              !any(grepl("NaN", output, fixed = TRUE)))
}

check_jn_absence <- function() {
    old_options <- options(warn = 2)
    on.exit(options(old_options))
    data <- expand.grid(x = c(-1, 1), z = c(-1, 0, 1), replicate = seq_len(5))
    data$y <- 1 + .1 * data$x + .2 * data$z + .05 * data$x * data$z +
              (data$replicate - 3)
    # Shift the predictors to exercise actual changes in centering.
    data$x <- data$x + 5
    data$z <- data$z + 10
    for (response_scale in c(1, 1e-8, 1e8)) {
        scaled <- data
        scaled$y <- scaled$y * response_scale
        check_no_jn_roots(scaled)
        check_no_jn_roots(scaled, centered = c("x", "z"))
    }

    # Existing objects without a status field keep their usual summary output.
    regular <- simpleSlope(lmres(mpg ~ wt * hp, data = mtcars), pred = "wt", mod1 = "hp")
    stopifnot(is.null(regular$jn_status), all(is.finite(regular$conf95)))
    legacy <- regular
    legacy$jn_status <- NULL
    legacy_summary <- summary(legacy)
    stopifnot(is.null(legacy_summary$jn_status),
              identical(legacy_summary$conf95, round(regular$conf95, 4)))
    output <- capture.output(print(legacy_summary))
    stopifnot(any(grepl("lower CI", output, fixed = TRUE)),
              !any(grepl("No real Johnson-Neyman bounds", output, fixed = TRUE)))
    # Missing limits alone must not be interpreted as a nonsignificant region.
    legacy_summary$conf95[,] <- NA_real_
    output <- capture.output(print(legacy_summary))
    stopifnot(!any(grepl("not significant", output, fixed = TRUE)))

    # Place a balanced, full-rank model near a tangency using the joint Wald
    # distance. Small changes cross from real roots to an uncertain negative
    # discriminant and then to a clearly negative discriminant.
    boundary <- expand.grid(x = c(-1, 1), z = c(-1, 0, 1), replicate = seq_len(5))
    boundary$noise <- boundary$replicate - 3
    reference <- lm(noise ~ x * z, data = boundary)
    covariance <- vcov(reference)[c("x", "x:z"), c("x", "x:z")]
    beta <- qt(.975, df.residual(reference)) * sqrt(diag(covariance)) / sqrt(2)
    for (delta in c(-1e-12, 1e-14, 1e-12)) {
        boundary$y <- 1 + .2 * boundary$z + boundary$noise +
                       (1 - delta) * (beta[1] * boundary$x + beta[2] * boundary$x * boundary$z)
        result <- simpleSlope(lmres(y ~ x * z, data = boundary), pred = "x", mod1 = "z")
        if (delta < 0) {
            stopifnot(is.null(result$jn_status), all(is.finite(result$conf95)),
                      result$conf95[1, 1] < result$conf95[1, 2])
        } else if (delta == 1e-14) {
            stopifnot(identical(result$jn_status, "unavailable"),
                      all(is.na(result$conf95)), !any(is.nan(result$conf95)),
                      identical(summary(result)$jn_status, "unavailable"))
            output <- capture.output(print(summary(result)))
            stopifnot(any(grepl("could not be determined reliably", output, fixed = TRUE)),
                      !any(grepl("not significant", output, fixed = TRUE)))
        } else stopifnot(identical(result$jn_status, "no_real_roots"))
    }
}

check_jn_absence()
