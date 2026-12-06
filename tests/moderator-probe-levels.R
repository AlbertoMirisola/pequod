library(pequod)

near <- function(actual, expected) {
    stopifnot(isTRUE(all.equal(unname(actual), unname(expected), tolerance = 1e-8)))
}

# Predict end points and derive each slope as the change for one unit of x
# directly from an independent lm fit. z and w are actual moderator values.
check_probe <- function(probe, reference, x, z, w = NULL) {
    grid <- if (is.null(w)) data.frame(z = z) else
        data.frame(z = rep(z, each = length(w)), w = rep(w, times = length(z)))
    stopifnot(is.matrix(probe$moderator_levels),
              identical(colnames(probe$moderator_levels), names(grid)),
              identical(rownames(probe$moderator_levels), rownames(probe$Points)))
    near(probe$moderator_levels, as.matrix(grid))
    endpoints <- cbind(predict(reference, transform(grid, x = x[1L])),
                       predict(reference, transform(grid, x = x[2L])))
    near(probe$Points, endpoints)
    tr <- delete.response(terms(reference))
    slopes <- model.matrix(tr, transform(grid, x = 1)) -
              model.matrix(tr, transform(grid, x = 0))
    estimates <- drop(slopes %*% coef(reference))
    errors <- sqrt(diag(slopes %*% vcov(reference) %*% t(slopes)))
    t_value <- estimates / errors
    expected <- cbind(estimates, errors, t_value, 2 * pt(-abs(t_value), df.residual(reference)))
    near(probe$simple_slope, expected)
    stopifnot(identical(rownames(probe$Points), rownames(probe$simple_slope)))

    s <- summary(probe)
    stopifnot(identical(s$moderator_levels, probe$moderator_levels))
    near(s$Points, round(endpoints, 4))
    expected[, 1:3] <- round(expected[, 1:3], 4)
    near(s$simple_slope, expected)
    invisible(capture.output(print(s)))

    if (is.null(w)) return(invisible(NULL))
    diffs <- probe$delta_slope
    stopifnot(is.matrix(diffs), nrow(diffs) == choose(nrow(grid), 2), ncol(diffs) == 3L)
    if (!nrow(diffs)) {
        stopifnot(identical(dim(s$delta_slope), c(0L, 3L)))
        return(invisible(NULL))
    }

    # Historical order for the four combinations LL, LH, HL, HH.
    pairs <- if (nrow(grid) == 4L) {
        rbind(c(4, 3), c(4, 2), c(4, 1), c(3, 1), c(3, 2), c(2, 1))
    } else matrix(c(2, 1), nrow = 1L)
    contrast <- slopes[pairs[, 1L], , drop = FALSE] - slopes[pairs[, 2L], , drop = FALSE]
    tests <- drop(contrast %*% coef(reference)) /
             sqrt(diag(contrast %*% vcov(reference) %*% t(contrast)))
    p <- 2 * pt(-abs(tests), df.residual(reference))
    near(diffs, cbind(tests, p, p.adjust(p, method = "bonferroni")))
    near(s$delta_slope[, 2:3, drop = FALSE], diffs[, 2:3, drop = FALSE])
}

d <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$hp / 100, w = mtcars$qsec / 10,
                q = rep(c(0, 1, 2, 3), length.out = nrow(mtcars)))
f2 <- y ~ x * z
f3 <- y ~ x * z * w
ref2 <- lm(f2, d)
ref3 <- lm(f3, d)
level <- function(x, k) mean(x) + k * sd(x)
standard <- c(-1, 1)
x <- level(d$x, standard)

for (fit in list(ref2, ref3)) {
    args <- list(object = fit, pred = "x", mod1 = "z")
    if ("w" %in% names(model.frame(fit))) args$mod2 <- "w"
    usual <- do.call(simpleSlope, args)
    explicit <- do.call(simpleSlope, c(args, list(mod1_sd = standard, mod2_sd = standard)))
    for (field in c("Points", "simple_slope", "conf95", "delta_slope")) {
        stopifnot(identical(usual[[field]], explicit[[field]]))
    }
}

usual <- simpleSlope(ref2, "x", "z")
unused <- simpleSlope(ref2, "x", "z", mod2_sd = "ignored")
stopifnot(identical(unused$simple_slope, usual$simple_slope))
for (k in list(0, c(2, -1, 0, 1, -2))) {
    probe <- simpleSlope(ref2, "x", "z", mod1_sd = k)
    check_probe(probe, ref2, x, level(d$z, sort(k)))
    stopifnot(identical(probe$conf95, usual$conf95),
              identical(probe$jn_status, usual$jn_status))
}

# Include non-symmetric levels with one moderator held fixed in each role.
for (z in list(c(0.75, -1.5), 0)) for (w in list(c(2, -0.25), 0.5)) {
    probe <- simpleSlope(ref3, "x", "z", "w", mod1_sd = z, mod2_sd = w)
    check_probe(probe, ref3, x, level(d$z, sort(z)), level(d$w, sort(w)))
}

wl <- function(x, k) weighted.mean(x, d$q) + k * sqrt(cov.wt(cbind(x), wt = d$q)$cov[1L, 1L])
centered <- d
for (v in c("x", "z", "w")) centered[[v]] <- d[[v]] - weighted.mean(d[[v]], d$q)
refw <- lm(f3, centered, weights = q)
for (residual in c(FALSE, TRUE)) {
    fit <- lmres(f3, d, weights = q, centered = c("x", "z", "w"), residual_centering = residual)
    probe <- simpleSlope(fit, "x", "z", "w", mod1_sd = c(-1.5, 0.75), mod2_sd = 0.5)
    check_probe(probe, refw, wl(centered$x, standard),
                wl(centered$z, c(-1.5, 0.75)), wl(centered$w, 0.5))
}

# A coded moderator ignores its own SD argument silently, even when it
# would otherwise be invalid. The continuous moderator still uses its input.
quiet <- function(expr) withCallingHandlers(expr, warning = function(w) stop(w),
                                            message = function(m) stop(m))
d$z <- mtcars$am
d$z[1L] <- 9 # this observation has zero weight
coded_fit <- lm(f3, d, weights = q)
probe <- quiet(simpleSlope(coded_fit, "x", "z", "w", coded = "z",
                           mod1_sd = "ignored", mod2_sd = c(0, 1.5)))
check_probe(probe, coded_fit, wl(d$x, standard), c(0, 1), wl(d$w, c(0, 1.5)))
probe <- quiet(simpleSlope(coded_fit, "x", "z", "w", coded = "w",
                           mod1_sd = 0, mod2_sd = 1:7))
check_probe(probe, coded_fit, wl(d$x, standard), wl(d$z, 0), range(d$w[d$q > 0]))

expect_error <- function(expr, arg) {
    error <- tryCatch(expr, error = identity)
    stopifnot(inherits(error, "error"), grepl(arg, conditionMessage(error), fixed = TRUE))
}
for (bad in list(numeric(), c(1, 1), NA_real_, Inf, NaN, "1", TRUE)) {
    expect_error(simpleSlope(ref2, "x", "z", mod1_sd = bad), "mod1_sd")
}
expect_error(simpleSlope(ref3, "x", "z", "w", mod1_sd = c(-1, 0, 1)), "mod1_sd")
expect_error(simpleSlope(ref3, "x", "z", "w", mod2_sd = c(-1, 0, 1)), "mod2_sd")
