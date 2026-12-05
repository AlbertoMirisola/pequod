library(pequod)

near <- function(x, y) {
    stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-8)))
}

# Build an independent ordinary-product lm and compare every plotted endpoint
# and slope SE using rows of its original model matrix. Use names containing
# both the historical separator and a literal colon, which cannot be parsed
# reliably by splitting coefficient labels.
d <- data.frame(y = mtcars$mpg, x.XX.z = mtcars$wt, q = 1 + mtcars$am)
d[["moderator:1"]] <- mtcars$hp / 100
d[["second moderator"]] <- mtcars$qsec / 10
vars <- c("x.XX.z", "moderator:1", "second moderator")
levels_at <- function(x, q) {
    weighted.mean(x, q) + c(-1, 1) * sqrt(cov.wt(cbind(x), wt = q)$cov[1, 1])
}
for (degree in 2:3) {
    predictors <- vars[seq_len(degree)]
    f <- if (degree == 2L) y ~ `moderator:1` * x.XX.z else
        y ~ 0 + `second moderator` * `moderator:1` * x.XX.z
    for (center in list("none", predictors)) {
        input <- d
        if (!identical(center, "none")) {
            for (name in center) {
                input[[name]] <- d[[name]] - weighted.mean(d[[name]], d$q)
            }
        }
        ref <- lm(f, input, weights = q)
        args <- list(pred = vars[1L], mod1 = vars[2L])
        lx <- levels_at(input[[vars[1L]]], input$q)
        lz <- levels_at(input[[vars[2L]]], input$q)
        low <- input[rep(1L, if (degree == 3L) 4L else 2L), predictors, drop = FALSE]
        low[[vars[1L]]] <- lx[1L]
        if (degree == 3L) {
            args$mod2 <- vars[3L]
            low[[vars[2L]]] <- rep(lz, each = 2L)
            low[[vars[3L]]] <- rep(levels_at(input[[vars[3L]]], input$q), 2L)
        } else low[[vars[2L]]] <- lz
        high <- low
        high[[vars[1L]]] <- lx[2L]
        values <- cbind(predict(ref, low), predict(ref, high))
        tr <- delete.response(terms(ref))
        L <- (model.matrix(tr, high) - model.matrix(tr, low)) / diff(lx)
        slopes <- drop(L %*% coef(ref))
        errors <- sqrt(diag(L %*% vcov(ref) %*% t(L)))
        fits <- list(ref, lmres(f, d, FALSE, center, weights = q),
                     lmres(f, d, TRUE, center, weights = q))
        for (fit in fits) {
            probe <- do.call(simpleSlope, c(list(object = fit), args))
            near(probe$Points, values)
            near(probe$simple_slope[, 1L], slopes)
            near(probe$simple_slope[, 2L], errors)
            near(probe$Df, df.residual(ref))
        }
    }
}

# Exact contrast-column labels may also contain punctuation. This is a
# binary treatment contrast, so its observed endpoints represent both groups.
d$group <- factor(ifelse(mtcars$am == 0L, "base", "high:class.XX.z"),
                  levels = c("base", "high:class.XX.z"))
ref <- lm(y ~ x.XX.z * group, d)
g <- "grouphigh:class.XX.z"
sl <- simpleSlope(ref, pred = "x.XX.z", mod1 = g, coded = g)
grid <- data.frame(x.XX.z = sl$X_1L, group = levels(d$group))
near(sl$Points[, 1L], predict(ref, grid))
grid$x.XX.z <- sl$X_1H
near(sl$Points[, 2L], predict(ref, grid))

# A saved legacy object with a residualized column but no product-basis fit
# must be readable from its own model frame even after the input data vanish.
old <- local({
    tmp <- data.frame(y = mtcars$mpg, x = mtcars$wt, z = mtcars$hp)
    tmp$x.XX.z <- residuals(lm(I(x*z) ~ x + z, tmp))
    structure(list(Stepfin = lm(y ~ x + z + x.XX.z, tmp),
                   call = quote(lmres(y ~ x*z, unavailable, residual_centering = TRUE))),
              class = "lmres")
})
ref <- lm(mpg ~ wt * hp, data = mtcars)
old_probe <- simpleSlope(old, pred = "x", mod1 = "z")
new_probe <- simpleSlope(ref, pred = "wt", mod1 = "hp")
near(old_probe$simple_slope, new_probe$simple_slope)
near(old_probe$Points, new_probe$Points)
