library(pequod)

near <- function(actual, expected) {
    stopifnot(isTRUE(all.equal(unname(actual), unname(expected), tolerance = 1e-8)))
}

# All controls are held at zero when computing conditional predictions.
# The two data grids give direct references for both the endpoints and the
# derivative with respect to x, without using any coefficients from pequod.
check_probes <- function(fit, reference, data, order) {
    levels_at <- function(v) mean(v) + c(-1, 1) * sd(v)
    if (order == 2L) {
        slopes <- simpleSlope(fit, "x", "z")
        grid <- data.frame(z = levels_at(data$z), u = 0)
    } else {
        slopes <- simpleSlope(fit, "x", "z", "w")
        grid <- data.frame(z = rep(levels_at(data$z), each = 2L),
                           w = rep(levels_at(data$w), times = 2L), u = 0)
    }
    x <- levels_at(data$x)
    low <- transform(grid, x = x[1L])
    high <- transform(grid, x = x[2L])
    points <- cbind(predict(reference, low), predict(reference, high))
    near(slopes$Points, points)
    near(c(slopes$X_1L, slopes$X_1H), x)
    design <- function(rows) model.matrix(delete.response(terms(reference)), rows)
    contrast <- (design(high) - design(low)) / diff(x)
    estimate <- drop(contrast %*% coef(reference))
    standard_error <- sqrt(diag(contrast %*% vcov(reference) %*% t(contrast)))
    statistic <- estimate / standard_error
    df <- df.residual(reference)
    near(slopes$Df, df)
    near(slopes$simple_slope,
         cbind(estimate, standard_error, statistic, 2 * pt(-abs(statistic), df)))

    if (order == 2L) {
        # A moderator translation in a model through the origin can change
        # the model. Test the original design contrast at each J-N boundary.
        bounds <- as.numeric(slopes$conf95)
        stopifnot(length(bounds) == 2L, all(is.finite(bounds)), bounds[1] < bounds[2])
        at_bounds <- data.frame(z = bounds, u = 0)
        con <- design(transform(at_bounds, x = 1)) - design(transform(at_bounds, x = 0))
        t_value <- drop(con %*% coef(reference)) /
                   sqrt(diag(con %*% vcov(reference) %*% t(con)))
        near(2 * pt(-abs(t_value), df), c(.05, .05))
    } else {
        pair <- rbind(c(4, 3), c(4, 2), c(4, 1), c(3, 1), c(3, 2), c(2, 1))
        change <- contrast[pair[, 1], ] - contrast[pair[, 2], ]
        t_value <- drop(change %*% coef(reference)) /
                   sqrt(diag(change %*% vcov(reference) %*% t(change)))
        p <- 2 * pt(-abs(t_value), df)
        near(slopes$delta_slope, cbind(t_value, p, p.adjust(p, "bonferroni")))
    }
    layers <- ggplot2::ggplot_build(PlotSlope(slopes))$data
    near(as.matrix(layers[[1]][c("x", "y", "xend", "yend")]),
         cbind(low$x, points[, 1], high$x, points[, 2]))
    near(as.matrix(layers[[2]][c("x", "y")]), cbind(low$x, points[, 1]))
    near(as.matrix(layers[[3]][c("x", "y")]), cbind(high$x, points[, 2]))
}

check_hierarchy <- function(input, order, intercept, mean_center, residual_center) {
    vars <- c("x", "z", if (order == 3L) "w")
    centered <- if (mean_center) vars else "none"
    data <- input
    if (mean_center) data[vars] <- lapply(input[vars], function(v) v - mean(v))
    # Alternate the two equivalent R spellings for omitting the intercept.
    make_formula <- function(rhs) {
        if (!intercept)
            rhs <- if (order == 2L) paste("0 +", rhs) else paste(rhs, "- 1")
        as.formula(paste("y ~", rhs))
    }
    main <- paste(vars, collapse = " + ")
    stage_terms <- c(main, if (order == 3L) paste0("(", main, ")^2"),
                     paste(vars, collapse = " * "))
    formulas <- lapply(paste(stage_terms, "+ u"), make_formula)
    ordinary <- lapply(formulas, lm, data = data)
    fit <- lmres(formulas[[order]], data = input, centered = centered,
                 residual_centering = residual_center)
    stages <- c("StepI", if (order == 3L) "StepII", "Stepfin")

    # An independent OLS projection supplies the expected design column for
    # a residualized interaction. Its lower-order raw and residualized terms
    # span the same space, including the constant only if the formula has one.
    original <- model.matrix(ordinary[[order]])
    projected <- original
    if (residual_center) {
        for (name in grep(":", colnames(original), value = TRUE)) {
            parts <- strsplit(name, ":", fixed = TRUE)[[1L]]
            lower <- parts
            if (length(parts) == 3L) {
                lower <- c(lower, combn(parts, 2L, paste, collapse = ":"))
            }
            if (intercept) lower <- c("(Intercept)", lower)
            projected[, name] <- qr.resid(qr(original[, lower, drop = FALSE]),
                                          original[, name])
        }
    }
    for (i in seq_along(stages)) {
        stage <- fit[[stages[i]]]
        ref <- ordinary[[i]]
        near(attr(terms(stage), "intercept"), as.integer(intercept))
        actual <- model.matrix(stage)
        names_raw <- gsub(".XX.", ":", colnames(actual), fixed = TRUE)
        stopifnot(setequal(names_raw, colnames(model.matrix(ref))))
        near(as.numeric(actual), as.numeric(projected[, names_raw, drop = FALSE]))
        near(fitted(stage), fitted(ref))
        near(residuals(stage), residuals(ref))
        near(df.residual(stage), df.residual(ref))
        near(summary(stage)$r.squared, summary(ref)$r.squared)
        if (!residual_center) near(coef(stage), coef(ref)[names_raw])
        beta <- coef(stage) * apply(projected[, names_raw, drop = FALSE], 2L, sd) /
                sd(data$y)
        beta[names_raw == "(Intercept)"] <- NA_real_
        near(fit[[paste0("beta.", stages[i])]], beta)
    }
    comparisons <- do.call(anova, unname(ordinary))
    for (name in c("Res.Df", "RSS", "F", "Pr(>F)"))
        near(fit$F_change[[name]], comparisons[[name]])
    reference <- ordinary[[order]]
    overall <- summary(fit)
    near(overall$R_squared, summary(reference)$r.squared)
    if (!intercept) stopifnot(is.null(overall$collinearity))
    near(overall$coefficients[, "beta"], round(fit$beta.Stepfin, 5))
    nested <- summary(fit, type = "nested")
    near(nested$stat[, "R^2 "],
         round(vapply(ordinary, function(m) summary(m)$r.squared, numeric(1)), 2))
    check_probes(fit, reference, data, order)
}

data <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$hp / 100,
                   w = mtcars$qsec / 10, u = mtcars$disp / 100)
for (order in 2:3) {
    for (intercept in c(FALSE, TRUE)) {
        for (mean_center in c(FALSE, TRUE)) {
            for (residual_center in c(FALSE, TRUE)) {
                check_hierarchy(data, order, intercept, mean_center, residual_center)
            }
        }
    }
}

# A missing constant need not leave one column for each variable: a factor
# can span several columns, and the lower-order model can have no columns.
factor_data <- transform(data, g = factor(mtcars$cyl))
for (formula in list(y ~ x - 1, y ~ 0 + g * x, y ~ 0 + x:z, y ~ 0)) {
    ref <- lm(formula, factor_data)
    for (residual_center in c(FALSE, TRUE)) {
        fit <- lmres(formula, factor_data, residual_centering = residual_center)
        stopifnot(attr(terms(fit$Stepfin), "intercept") == 0L)
        near(fitted(fit$Stepfin), fitted(ref))
        near(residuals(fit$Stepfin), residuals(ref))
        near(df.residual(fit$Stepfin), df.residual(ref))
        if (!residual_center) {
            names_raw <- gsub(".XX.", ":", names(coef(fit$Stepfin)), fixed = TRUE)
            stopifnot(setequal(names_raw, names(coef(ref))))
            near(coef(fit$Stepfin), coef(ref)[names_raw])
        }
        near(summary(fit)$R_squared, summary(ref)$r.squared)
        if (identical(formula, y ~ 0 + x:z)) {
            null_fit <- lm(y ~ 0, factor_data)
            near(fitted(fit$StepI), fitted(null_fit))
            near(fit$F_change[["F"]], anova(null_fit, ref)[["F"]])
        }
    }
}

# Before product-basis fits were stored, the model frame and call were the
# only persistent inputs. Probe that representation after the original local
# data and the variable used as a centering flag have gone out of scope.
legacy_fit <- function(order) {
    local_data <- data
    rc <- TRUE
    formula <- if (order == 2L) y ~ x * z + u else y ~ x * z * w + u
    fit <- lmres(formula, local_data, residual_centering = rc)
    fit$raw.fit <- NULL
    fit$residual_centering <- NULL
    fit
}
for (order in 2:3) {
    ref <- lm(if (order == 2L) y ~ x * z + u else y ~ x * z * w + u, data)
    check_probes(legacy_fit(order), ref, data, order)
}

# If two binary variables coincide, so does their product. A residual that
# consists of round-off error must not create another estimable coefficient.
binary <- transform(data, x = mtcars$am, z = mtcars$am)
for (formula in list(y ~ x * z, y ~ 0 + x * z)) {
    ref <- lm(formula, binary)
    m <- lmres(formula, binary, residual_centering = TRUE)
    near(m$Stepfin$rank, ref$rank)
    near(fitted(m$Stepfin), fitted(ref))
    error <- tryCatch(simpleSlope(m, "x", "z"), error = identity)
    stopifnot(inherits(error, "error"), grepl("not estimable", conditionMessage(error)))
}

# Duplicating an unrelated control leaves the requested slopes estimable.
d <- transform(data, duplicate_u = u)
m <- lmres(y ~ 0 + x * z + u + duplicate_u, d, residual_centering = TRUE)
check_probes(m, lm(y ~ 0 + x * z + u, d), d, 2L)

error <- tryCatch(lmres(y ~ x * z + offset(u), data), error = identity)
stopifnot(inherits(error, "error"), grepl("offset", conditionMessage(error)))
