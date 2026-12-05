library(pequod)

# Absolute tolerances would incorrectly accept zero for very small p-values.
check_slope_probabilities <- function(actual, expected) {
    stopifnot(length(actual) == length(expected),
              all(is.finite(actual)), all(is.finite(expected)),
              all(expected > 0 & expected <= 1),
              all(abs(actual / expected - 1) < 1e-8))
}

check_slope_p_values <- function(data, three_way = FALSE) {
    formula <- if (three_way) y ~ x * z * w else y ~ x * z
    reference <- lm(formula, data = data)
    fit <- lmres(formula, data = data)
    result <- if (three_way) simpleSlope(fit, pred = "x", mod1 = "z", mod2 = "w")
              else simpleSlope(fit, pred = "x", mod1 = "z")
    summarized <- summary(result)

    levels_at <- function(x) mean(x) + c(-1, 1) * sd(x)
    lower <- if (three_way) {
        data.frame(x = 0, z = rep(levels_at(data$z), each = 2),
                   w = rep(levels_at(data$w), times = 2))
    } else data.frame(x = 0, z = levels_at(data$z))
    upper <- lower
    upper$x <- 1
    terms <- delete.response(terms(reference))
    slopes <- model.matrix(terms, upper) - model.matrix(terms, lower)
    estimates <- drop(slopes %*% coef(reference))
    errors <- sqrt(diag(slopes %*% vcov(reference) %*% t(slopes)))
    statistics <- estimates / errors
    # Independently obtain two-sided t probabilities from T^2 ~ F(1, df).
    expected_p <- pf(statistics^2, 1, df.residual(reference), lower.tail = FALSE)
    check_slope_probabilities(result$simple_slope[, 4], expected_p)
    check_slope_probabilities(summarized$simple_slope[, 4], expected_p)
    stopifnot(
        isTRUE(all.equal(unname(result$simple_slope[, 1:3]),
                         unname(cbind(estimates, errors, statistics)), tolerance = 1e-9)),
        identical(summarized$simple_slope[, 4], result$simple_slope[, 4]),
        identical(summarized$simple_slope[, 1:3], round(result$simple_slope[, 1:3], 4)),
        identical(summarized$Points, round(result$Points, 4)),
        result$Df == df.residual(reference), identical(summarized$Df, result$Df)
    )

    if (three_way) {
        pairs <- rbind(c(4, 3), c(4, 2), c(4, 1), c(3, 1), c(3, 2), c(2, 1))
        contrasts <- slopes[pairs[, 1], , drop = FALSE] -
                     slopes[pairs[, 2], , drop = FALSE]
        differences <- drop(contrasts %*% coef(reference))
        difference_errors <- sqrt(diag(contrasts %*% vcov(reference) %*% t(contrasts)))
        difference_t <- differences / difference_errors
        ordinary_p <- pf(difference_t^2, 1, df.residual(reference), lower.tail = FALSE)
        expected <- cbind(ordinary_p, p.adjust(ordinary_p, method = "bonferroni"))
        check_slope_probabilities(result$delta_slope[, 2:3], expected)
        check_slope_probabilities(summarized$delta_slope[, 2:3], expected)
        stopifnot(
            isTRUE(all.equal(unname(result$delta_slope[, 1]),
                             unname(difference_t), tolerance = 1e-9)),
            identical(summarized$delta_slope[, 2:3], result$delta_slope[, 2:3]),
            identical(summarized$delta_slope[, 1], round(result$delta_slope[, 1], 4))
        )
    } else stopifnot(identical(summarized$conf95, round(result$conf95, 4)))
    result
}

data <- data.frame(y = mtcars$mpg, x = as.numeric(scale(mtcars$wt)),
                   z = as.numeric(scale(mtcars$hp)), w = as.numeric(scale(mtcars$qsec)))
ordinary_two <- check_slope_p_values(data)
ordinary_three <- check_slope_p_values(data, three_way = TRUE)
# This fixture includes nonsignificant tests and Bonferroni values capped at 1.
stopifnot(any(ordinary_three$delta_slope[, 2] > 0.1),
          any(ordinary_three$delta_slope[, 3] == 1))

# Strong, non-perfect relationships exercise cancellation in 1 - pt(...).
strong <- data
strong$y <- 1 + .8 * strong$x + .6 * strong$z + .5 * strong$x * strong$z +
            .02 * sin(seq_len(nrow(strong)))
tiny_two <- check_slope_p_values(strong)
strong$y <- strong$y + .3 * strong$w + .4 * strong$x * strong$w +
            .2 * strong$z * strong$w + .3 * strong$x * strong$z * strong$w
tiny_three <- check_slope_p_values(strong, three_way = TRUE)
stopifnot(any(tiny_two$simple_slope[, 4] < 1e-20),
          any(tiny_three$simple_slope[, 4] < 1e-20),
          any(tiny_three$delta_slope[, 2:3] < 1e-20))

check_printed_slope_p_values <- function() {
    old_options <- options(digits = 7, width = 200, OutDec = ".", show.signif.stars = TRUE)
    on.exit(options(old_options))
    row_values <- function(output, label) {
        lines <- trimws(output)
        # Points precede slope tables, so take the last matching row.
        line <- tail(lines[startsWith(lines, paste0(label, " "))], 1)
        stopifnot(length(line) == 1L)
        strsplit(trimws(substring(line, nchar(label) + 1)), "[[:space:]]+")[[1]]
    }
    # The former summary rounded this p (~1.94e-08) to zero and printed <2e-16.
    printed <- capture.output(print(summary(ordinary_two)))
    values <- row_values(printed, rownames(ordinary_two$simple_slope)[1])
    stopifnot(abs(as.numeric(values[4]) / ordinary_two$simple_slope[1, 4] - 1) < .05)
    printed <- capture.output(print(summary(ordinary_three)))
    values <- row_values(printed, rownames(ordinary_three$simple_slope)[1])
    stopifnot(abs(as.numeric(values[4]) / ordinary_three$simple_slope[1, 4] - 1) < .05)

    printed <- capture.output(print(summary(tiny_three)))
    # Both probability columns must retain values above R's display threshold.
    index <- which(tiny_three$delta_slope[, 2] > .Machine$double.eps &
                   tiny_three$delta_slope[, 3] < 1e-6)[1]
    stopifnot(!is.na(index))
    values <- row_values(printed, rownames(tiny_three$delta_slope)[index])
    stopifnot(all(abs(as.numeric(values[2:3]) /
                     tiny_three$delta_slope[index, 2:3] - 1) < .01),
              identical(tail(values, 1), "***"))
    # Smaller unadjusted probabilities also survive formatting of column two.
    index <- which(tiny_three$delta_slope[, 2] < 1e-20)[1]
    values <- row_values(printed, rownames(tiny_three$delta_slope)[index])
    stopifnot(abs(as.numeric(values[2]) / tiny_three$delta_slope[index, 2] - 1) < .01)
}

check_printed_slope_p_values()
