library(pequod)

near <- function(x, ref) {
    stopifnot(isTRUE(all.equal(unname(x), unname(ref), tolerance = 1e-8)))
}

# Sample SD with normalized observation weights, using R's reference
# implementation. cov.wt() gives the ordinary sample SD for equal weights.
wsd <- function(x, q) sqrt(as.numeric(cov.wt(cbind(x), wt = q)$cov))
level <- function(x, q, coded) {
    if (coded) range(x[q > 0]) else weighted.mean(x, q) + c(-1, 1) * wsd(x, q)
}

check_probes <- function(fit, ref, d, three, coded = FALSE) {
    vars <- c("x", "z", if (three) "w")
    s <- simpleSlope(fit, "x", "z", if (three) "w" else "none",
                     coded = if (coded) vars else "none")
    x <- level(d$x, d$q, coded)
    z <- level(d$z, d$q, coded)
    grid <- if (three) {
        data.frame(z = rep(z, each = 2L), w = rep(level(d$w, d$q, coded), 2L))
    } else data.frame(z = z)
    low <- transform(grid, x = x[1L], u = 0)
    high <- transform(grid, x = x[2L], u = 0)
    points <- cbind(predict(ref, low), predict(ref, high))
    near(c(s$X_1L, s$X_1H), x)
    near(s$Points, points)
    terms_x <- delete.response(terms(ref))
    L <- (model.matrix(terms_x, high) - model.matrix(terms_x, low)) / diff(x)
    slope <- drop(L %*% coef(ref))
    se <- sqrt(diag(L %*% vcov(ref) %*% t(L)))
    t_value <- slope / se
    near(s$Df, df.residual(ref))
    near(s$simple_slope, cbind(slope, se, t_value, 2 * pt(-abs(t_value), s$Df)))
    layers <- ggplot2::ggplot_build(PlotSlope(s))$data
    near(as.matrix(layers[[1]][c("x", "y", "xend", "yend")]),
         cbind(low$x, points[, 1L], high$x, points[, 2L]))
    if (!three) {
        bounds <- as.numeric(s$conf95)
        stopifnot(length(bounds) == 2L, all(is.finite(bounds)), bounds[1L] < bounds[2L])
        at_bounds <- data.frame(z = bounds, u = 0)
        C <- model.matrix(terms_x, transform(at_bounds, x = 1)) -
             model.matrix(terms_x, transform(at_bounds, x = 0))
        t <- drop(C %*% coef(ref)) / sqrt(diag(C %*% vcov(ref) %*% t(C)))
        near(2 * pt(-abs(t), s$Df), c(.05, .05))
    } else {
        a <- c(4, 4, 4, 3, 3, 2)
        b <- c(3, 2, 1, 1, 2, 1)
        C <- L[a, ] - L[b, ]
        t <- drop(C %*% coef(ref)) / sqrt(diag(C %*% vcov(ref) %*% t(C)))
        p <- 2 * pt(-abs(t), s$Df)
        near(s$delta_slope, cbind(t, p, p.adjust(p, "bonferroni")))
    }
}

# 'selected' is filtered manually, with the original row indexes in the
# requested order. Center each variable before dropping incomplete model
# rows, matching the established definition in lmres().
check_fit <- function(fit, selected, three, intercept, center, residual) {
    vars <- c("x", "z", if (three) "w")
    d <- selected[!is.na(selected$q), , drop = FALSE]
    if (center) {
        for (v in vars) d[[v]] <- d[[v]] - weighted.mean(d[[v]], d$q, na.rm = TRUE)
    }
    d <- d[complete.cases(d[c("y", vars, "u")]), , drop = FALSE]
    main <- paste(vars, collapse = "+")
    rhs <- c(main, if (three) paste0("(", main, ")^2"), paste(vars, collapse = "*"))
    refs <- lapply(rhs, function(s) {
        f <- reformulate(c(s, "u"), response = "y", intercept = intercept)
        lm(f, d, weights = q)
    })
    final <- refs[[length(refs)]]
    raw <- model.matrix(final)
    target <- raw
    if (residual) {
        # Independent projection in sqrt(weight)-scaled coordinates.
        # Evaluate residuals also at the zero-weight rows, on their original scale.
        for (name in grep(":", colnames(raw), value = TRUE)) {
            parts <- strsplit(name, ":", fixed = TRUE)[[1L]]
            parents <- c(if (intercept) "(Intercept)", parts,
                         if (length(parts) == 3L) combn(parts, 2L, paste, collapse = ":"))
            A <- raw[, parents, drop = FALSE]
            b <- qr.solve(sqrt(d$q) * A, sqrt(d$q) * raw[, name])
            target[, name] <- raw[, name] - A %*% b
        }
    }
    stages <- c("StepI", if (three) "StepII", "Stepfin")
    for (i in seq_along(stages)) {
        m <- fit[[stages[i]]]
        ref <- refs[[i]]
        stopifnot(identical(rownames(model.frame(m)), rownames(d)))
        near(weights(m), d$q)
        near(nobs(m), nobs(ref))
        near(df.residual(m), df.residual(ref))
        near(fitted(m), fitted(ref))
        near(residuals(m), residuals(ref))
        near(summary(m)$r.squared, summary(ref)$r.squared)
        actual <- model.matrix(m)
        names_raw <- gsub(".XX.", ":", colnames(actual), fixed = TRUE)
        expected <- target[, names_raw, drop = FALSE]
        near(as.numeric(actual), as.numeric(expected))
        # Estimate and covariance in the fitted basis (including residualized
        # products), from the weighted normal equations.
        bread <- solve(crossprod(sqrt(d$q) * expected))
        b <- drop(bread %*% crossprod(expected, d$q * d$y))
        near(coef(m), b)
        near(vcov(m), bread * deviance(ref) / df.residual(ref))
        beta <- b * apply(expected, 2L, wsd, q = d$q) / wsd(d$y, d$q)
        beta[names_raw == "(Intercept)"] <- NA_real_
        near(fit[[paste0("beta.", stages[i])]], beta)
    }
    change <- do.call(anova, refs)
    for (name in c("Res.Df", "RSS", "F", "Pr(>F)")) near(fit$F_change[[name]], change[[name]])
    overall <- summary(fit)
    near(overall$R_squared, summary(final)$r.squared)
    near(as.numeric(overall$residuals["Mean"]),
         round(weighted.mean(residuals(final), d$q), 4))
    check_probes(fit, final, d, three)
    invisible(list(ref = final, d = d))
}

set.seed(8041)
n <- 60L
d <- data.frame(x = rnorm(n) + 1, z = rnorm(n) - .6, w = rnorm(n) + .3,
                u = runif(n), q = rep(c(0, .1, .5, 1, 2, 3.7), length.out = n))
d$y <- with(d, .8 + .5 * x + .7 * z - .9 * x * z + .3 * x * z * w + .2 * u) + rnorm(n)
rownames(d) <- paste0("case", seq_len(n))
# Give a zero-weight row extreme but finite values; it must affect neither
# the inferred coded range nor the weighted mean and SD.
d[1L, c("x", "z", "w")] <- c(-9, 9, -9)

for (three in c(FALSE, TRUE)) for (intercept in c(FALSE, TRUE)) {
    vars <- c("x", "z", if (three) "w")
    f <- reformulate(c(paste(vars, collapse = "*"), "u"), "y", intercept = intercept)
    for (center in c(FALSE, TRUE)) for (residual in c(FALSE, TRUE)) {
        m <- lmres(f, d, centered = if (center) vars else "none",
                   residual_centering = residual, weights = q)
        ref <- check_fit(m, d, three, intercept, center, residual)
        if (!intercept && center && residual) check_probes(m, ref$ref, ref$d, three, TRUE)
    }
}

# Rescaling all weights preserves inference and moderator probe values.
# Constant positive weights recover the existing unweighted convention.
compare_fits <- function(a, b) {
    for (name in c("StepI", "StepII", "Stepfin")) {
        near(coef(a[[name]]), coef(b[[name]]))
        near(vcov(a[[name]]), vcov(b[[name]]))
        near(a[[paste0("beta.", name)]], b[[paste0("beta.", name)]])
    }
    s <- simpleSlope(a, "x", "z", "w")
    t <- simpleSlope(b, "x", "z", "w")
    near(s$Points, t$Points)
    near(s$simple_slope, t$simple_slope)
}
f <- y ~ 0 + x * z * w + u
vars <- c("x", "z", "w")
compare_fits(lmres(f, d, TRUE, vars, weights = q),
             lmres(f, d, TRUE, vars, weights = 17 * q))
compare_fits(lmres(f, d, TRUE, vars),
             lmres(f, d, TRUE, vars, weights = rep(4, n)))

# Check column precedence over a same-named external variable, external
# weights, logical selection, repeated and reordered indices and missing
# rows in the selector, the weights, predictors, response and covariate.
miss <- d
miss$q[4L] <- NA_real_
miss$x[8L] <- miss$z[15L] <- miss$y[20L] <- miss$u[21L] <- NA_real_
q <- rev(d$q)
idx <- c(31:2, NA_integer_, 5L, 8L, 6L, 40:48)
m <- lmres(f, miss, TRUE, vars, subset = idx, weights = q)
check_fit(m, miss[idx, , drop = FALSE], TRUE, FALSE, TRUE, TRUE)
outside <- miss$q * (1 + seq_len(n) / n)
m <- lmres(f, miss, TRUE, vars, subset = idx, weights = outside)
miss$q <- outside
check_fit(m, miss[idx, , drop = FALSE], TRUE, FALSE, TRUE, TRUE)
m <- lmres(f, miss, TRUE, vars, subset = z > -.8, weights = q)
check_fit(m, miss[miss$z > -.8, , drop = FALSE], TRUE, FALSE, TRUE, TRUE)

# Weights are not extra variables in a dot formula. A real predictor named
# 'weights' remains a predictor, including when a stored stage is updated.
dots <- d[c("y", "x", "z")]
dots$weights <- d$u
observation_weights <- d$q
m <- lmres(y ~ . + x:z, dots, weights = observation_weights)
ref <- lm(y ~ . + x:z, dots, weights = observation_weights)
near(fitted(m$Stepfin), fitted(ref))
near(vcov(m$Stepfin), vcov(ref))
near(coef(update(m$Stepfin)), coef(m$Stepfin))

# Invalid vectors should not silently change the fit.
for (bad in list(letters, numeric(2L), rep(-1, n), rep(0, n),
                 rep(Inf, n), rep(NA_real_, n))) {
    failure <- tryCatch(lmres(f, d, weights = bad), error = identity)
    stopifnot(inherits(failure, "error"))
}
