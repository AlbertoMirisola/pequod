library(pequod)

check_jn_threshold <- function(data, centered = "none") {
    fit <- lmres(y ~ x * z, data = data, centered = centered)
    result <- simpleSlope(fit, pred = "x", mod1 = "z")
    bounds <- as.numeric(result$conf95)
    stopifnot(length(bounds) == 2L, all(is.finite(bounds)), bounds[1] < bounds[2],
              identical(dim(result$conf95), c(1L, 2L)),
              identical(colnames(result$conf95), c("lower CI", "upper CI")))

    # Match the package's centering before lm omits incomplete cases.
    reference_data <- data
    if (!identical(centered, "none")) {
        for (name in centered) {
            reference_data[[name]] <- data[[name]] - mean(data[[name]], na.rm = TRUE)
        }
    }
    reference <- lm(y ~ x * z, data = reference_data)
    stopifnot(result$Df == df.residual(reference))

    # Independently refit an ordinary lm at each reported moderator boundary.
    # Its x coefficient tests exactly the conditional slope at that boundary.
    p_at_boundary <- vapply(bounds, function(boundary) {
        shifted <- reference_data
        shifted$z <- shifted$z - boundary
        conditional <- lm(y ~ x * z, data = shifted)
        summary(conditional)$coefficients["x", "Pr(>|t|)"]
    }, numeric(1))
    stopifnot(all(abs(p_at_boundary - 0.05) < 1e-8),
              identical(summary(result)$conf95, round(result$conf95, 4)))
    bounds
}

make_jn_data <- function(nx, nz) {
    data <- expand.grid(x = seq(-1, 1, length.out = nx),
                        z = seq(-2, 2, length.out = nz))
    data$y <- 1 + .8 * data$x + .3 * data$z + .6 * data$x * data$z +
              .25 * sin(seq_len(nrow(data)))
    data
}

cars <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$hp)
incomplete <- cars
incomplete$x[1] <- NA_real_
incomplete$z[2] <- NA_real_
fixtures <- list(cars, make_jn_data(2, 6), make_jn_data(10, 40), incomplete)

# Cover small and large residual df, raw and centered moderator scales, and NA.
for (data in fixtures) {
    raw <- check_jn_threshold(data)
    centered <- check_jn_threshold(data, centered = c("x", "z"))
    stopifnot(isTRUE(all.equal(centered, raw - mean(data$z, na.rm = TRUE),
                              tolerance = 1e-8)))
}
