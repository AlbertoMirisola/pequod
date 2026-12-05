library(pequod)

# Use relative comparisons: an absolute tolerance could accept zero in place
# of a small, nonzero p-value.
check_probabilities <- function(actual, expected) {
    actual <- as.numeric(actual)
    expected <- as.numeric(expected)
    stopifnot(
        length(actual) == length(expected),
        all(is.finite(actual)),
        all(is.finite(expected)),
        all(expected > 0),
        all(abs(actual / expected - 1) < 1e-10)
    )
}

model_p_value <- function(fit) {
    f <- summary(fit)$fstatistic
    pf(f[1], f[2], f[3], lower.tail = FALSE)
}

formulas <- list(mpg ~ wt + hp, mpg ~ wt * hp, mpg ~ wt * hp * qsec)
configurations <- list(
    list(centered = "none", residual_centering = FALSE),
    list(centered = c("wt", "hp", "qsec"), residual_centering = FALSE),
    list(centered = c("wt", "hp", "qsec"), residual_centering = TRUE)
)

for (configuration in configurations) {
    for (formula in formulas) {
        fit <- lmres(formula, data = mtcars,
                     centered = configuration$centered,
                     residual_centering = configuration$residual_centering)
        ordinary <- summary(fit)
        reference <- summary(fit$Stepfin)
        check_probabilities(ordinary$coefficients[, "p.value"],
                            reference$coefficients[, "Pr(>|t|)"])
        # The default print method computes its model p-value from this field.
        stopifnot(identical(ordinary$fstatistic, reference$fstatistic))

        steps <- switch(fit$regr.order,
                        list(fit$Stepfin),
                        list(fit$StepI, fit$Stepfin),
                        list(fit$StepI, fit$StepII, fit$Stepfin))
        nested <- summary(fit, type = "nested")
        expected <- unlist(lapply(steps, function(step) {
            summary(step)$coefficients[, "Pr(>|t|)"]
        }), use.names = FALSE)
        actual <- nested$coefficients[, "p.value"]
        check_probabilities(actual[!is.na(actual)], expected)
        check_probabilities(nested$stat[, "p.value"],
                            vapply(steps, model_p_value, numeric(1)))
    }
}

# This coefficient p-value is about 1.69e-08, above machine epsilon but below
# the former five-decimal rounding threshold. Both summaries must print it
# as a nonzero number, rather than as an artificial < 2e-16 bound.
check_printed_small_p_value <- function() {
    old_options <- options(digits = 7)
    on.exit(options(old_options))
    fit <- lmres(mpg ~ wt * hp, data = mtcars, centered = c("wt", "hp"))
    for (type in c("default", "nested")) {
        output <- capture.output(print(summary(fit, type = type)))
        lines <- grep("^wt[[:space:]]", output, value = TRUE)
        # Default output also includes a collinearity row; nested output
        # includes a coefficient row for each model, with the final one last.
        line <- if (type == "default") lines[1] else tail(lines, 1)
        stopifnot(length(line) == 1L,
                  grepl("e-08", line, fixed = TRUE),
                  !grepl("<", line, fixed = TRUE))

        model_line <- grep(if (type == "default") "^Model[[:space:]]"
                           else "^Model 2:", output, value = TRUE)
        model_line <- model_line[grepl("e-13", model_line, fixed = TRUE)]
        stopifnot(length(model_line) == 1L,
                  !grepl("<", model_line, fixed = TRUE))
    }
}

check_printed_small_p_value()
