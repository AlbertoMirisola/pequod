library(pequod)

near <- function(x, y, tolerance = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))
}

# Each reference builds ordinary interaction columns from the original user
# formula. Compute training means once; held-out rows never enter the fit.
d <- transform(mtcars, y = mpg, x = wt, z = hp / 100, w = qsec / 10,
               q = ifelse(am == 1, 4, 1))
train <- seq_len(nrow(d)) %% 4 != 0
obs <- d[!train, , drop = FALSE]
for (three in c(FALSE, TRUE)) {
    vars <- c("x", "z", if (three) "w")
    for (intercept in c(FALSE, TRUE)) {
        f <- reformulate(paste(vars, collapse = "*"), response = "y", intercept = intercept)
        for (center in c(FALSE, TRUE)) {
            # Test the unweighted and weighted preprocessing recipes.
            weights <- if (center) d$q else NULL
            ref_data <- d[train, , drop = FALSE]
            new_data <- obs
            if (center) {
                for (v in vars) {
                    mu <- weighted.mean(ref_data[[v]], ref_data$q)
                    ref_data[[v]] <- ref_data[[v]] - mu
                    new_data[[v]] <- new_data[[v]] - mu
                }
            }
            ref <- if (center) lm(f, ref_data, weights = q) else lm(f, ref_data)
            for (residual in c(FALSE, TRUE)) {
                fit <- lmres(f, d, centered = if (center) vars else "none",
                             residual_centering = residual, weights = weights,
                             subset = train)
                # The caller only supplies predictor values on the original scale.
                new <- obs[vars]
                for (model in list(fit, fit$Stepfin)) {
                    X <- model.matrix(model, data = new)
                    stopifnot(identical(colnames(X), names(coef(model))))
                    near(model.matrix(model, data = model.frame(model)), model.matrix(model))
                    near(predict(model, model.frame(model)), fitted(model))
                    p <- predict(model, new, interval = "confidence", se.fit = TRUE)
                    expected <- predict(ref, new_data, interval = "confidence", se.fit = TRUE)
                    near(p, expected)
                    near(drop(X %*% coef(model)), p$fit[, "fit"])
                    near(sqrt(diag(X %*% vcov(model) %*% t(X))), p$se.fit)
                    near(predict(model, new[1, , drop = FALSE]), p$fit[1, "fit"])
                    by_term <- predict(model, new, type = "terms")
                    near(rowSums(by_term) + attr(by_term, "constant"), p$fit[, "fit"])
                    stopifnot(identical(colnames(by_term), attr(terms(ref), "term.labels")))
                }
                saved <- unserialize(serialize(fit, NULL))
                near(predict(saved, new), expected$fit[, "fit"])
                if (three) {
                    lower <- update(ref, . ~ . - x:z:w)
                    near(predict(saved$StepII, new), predict(lower, new_data))
                }
            }
        }
    }
}

# A multi-column factor term must keep all its columns under the same term,
# including in prediction SEs and contribution tables. Reversed new-data
# factor levels and an omitted row exercise native lm's reconstruction.
fd <- transform(d, group = factor(cyl))
fit <- lmres(y ~ x * group, fd, centered = "x", residual_centering = TRUE,
             weights = q)
ref_data <- fd
ref_data$x <- ref_data$x - weighted.mean(fd$x, fd$q)
ref <- lm(y ~ x * group, ref_data, weights = q)
new <- fd[1:5, c("x", "group", "q")]
new$group <- factor(new$group, levels = rev(levels(fd$group)))
new$x[3] <- NA
standard <- new
standard$x <- new$x - weighted.mean(fd$x, fd$q)
near(predict(fit, new, interval = "prediction", weights = ~ q),
     predict(ref, standard, interval = "prediction", weights = ~ q))
near(predict(fit, new, na.action = na.omit), predict(ref, standard, na.action = na.omit))
parts <- predict(fit, new, type = "terms", se.fit = TRUE)
stopifnot(identical(colnames(parts$fit), c("x", "group", "x:group")))
near(rowSums(parts$fit) + attr(parts$fit, "constant"), predict(ref, standard))
X <- model.matrix(fit, data = new)
Xdev <- sweep(X, 2, colMeans(model.matrix(fit)))
for (i in seq_len(ncol(parts$fit))) {
    cols <- which(attr(X, "assign") == i)
    B <- Xdev[, cols, drop = FALSE]
    near(parts$fit[, i], drop(B %*% coef(fit)[cols]))
    near(parts$se.fit[, i], sqrt(diag(B %*% vcov(fit)[cols, cols] %*% t(B))))
}
stopifnot(inherits(try(predict(fit, data.frame(x = 2, group = "new")), silent = TRUE),
                   "try-error"))

# Data-dependent transformations must use their fitted constants even when
# predicting a single observation (poly cannot be re-fitted on one row).
polyfit <- lmres(y ~ poly(x, 2) * z, d, centered = "x", residual_centering = TRUE)
polyref <- lm(y ~ poly(x, 2) * z, transform(d, x = x - mean(x)))
one <- obs[1, , drop = FALSE]
near(predict(polyfit, one), predict(polyref, transform(one, x = x - mean(d$x))))
near(predict(polyfit$StepI, one),
     predict(update(polyref, . ~ . - poly(x, 2):z), transform(one, x = x - mean(d$x))))

if ("rankdeficient" %in% names(formals(stats::predict.lm))) {
    d$duplicate <- d$x
    singular <- lmres(y ~ x * z + duplicate, d, residual_centering = TRUE)
    test <- d[1:2, , drop = FALSE]
    test$duplicate[2] <- test$duplicate[2] + 1
    stopifnot(identical(is.na(unname(predict(singular, test, rankdeficient = "NA"))),
                        c(FALSE, TRUE)))
}

# Empty hierarchical stages also predict the requested number of rows.
for (f in list(y ~ 0, y ~ 1)) {
    m <- lmres(f, d, weights = q)
    pred <- predict(m, obs, interval = "confidence", se.fit = TRUE)
    stopifnot(nrow(pred$fit) == nrow(obs), length(pred$se.fit) == nrow(obs),
              nrow(predict(m, obs, type = "terms")) == nrow(obs))
    near(pred$residual.scale, sigma(m))
}

# Weighted prediction intervals must be calculated using the fitted rows'
# weights before the omitted rows are inserted into the returned result.
excluded <- d
excluded$z[c(2, 5)] <- NA
m <- lmres(y ~ x * z, excluded, weights = q, na.action = na.exclude,
           centered = "x", residual_centering = TRUE)
standard <- transform(excluded, x = x - weighted.mean(x, q))
ref <- lm(y ~ x * z, standard, weights = q, na.action = na.omit)
compare_intervals <- function(actual_args, ref_args) {
    args <- list(interval = "prediction", se.fit = TRUE)
    actual <- suppressWarnings(do.call(predict, c(list(object = m), args, actual_args)))
    reference <- suppressWarnings(do.call(predict, c(list(object = ref), args, ref_args)))
    for (component in c("fit", "se.fit")) {
        expected <- napredict(m$na.action, reference[[component]])
        stopifnot(isTRUE(all.equal(actual[[component]], expected, tolerance = 1e-8)))
    }
}
compare_intervals(list(), list())
compare_intervals(list(weights = weights(m)), list(weights = weights(ref)))
v <- seq_len(nrow(excluded)) / 10
compare_intervals(list(pred.var = v), list(pred.var = v[-m$na.action]))

# A skipped positional pred.var must still use predict.lm's default when
# the following prediction weights are supplied.
positional <- suppressWarnings(predict(m, , TRUE, NULL, Inf, "prediction", .95,
                                       "response", NULL, na.pass, , weights(m)))
named <- suppressWarnings(predict(m, se.fit = TRUE, interval = "prediction", weights = weights(m)))
stopifnot(isTRUE(all.equal(positional, named)))
