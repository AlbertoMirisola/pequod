library(pequod)

near <- function(x, y) stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-7)))
d <- transform(mtcars, w = 1 + am)
ref <- lm(mpg ~ wt * hp, d, weights = w)
at <- list(wt = c(2.5, 3.5), hp = c(100, 150))
for (center in list("none", c("wt", "hp"))) {
    for (residual in c(FALSE, TRUE)) {
        fit <- lmres(mpg ~ wt * hp, d, residual_centering = residual,
                     centered = center, weights = w)
        if (requireNamespace("broom", quietly = TRUE)) {
            tab <- broom::tidy(fit, conf.int = TRUE)
            stopifnot(identical(tab$term, names(coef(fit))))
            near(tab$estimate, coef(fit))
            near(tab$std.error, sqrt(diag(vcov(fit))))
            near(tab$conf.low, confint(fit)[, 1L])
            near(broom::glance(fit)$r.squared, summary(ref)$r.squared)
        }
        if (requireNamespace("emmeans", quietly = TRUE)) {
            for (model in list(fit, fit$Stepfin)) {
                estimates <- as.data.frame(emmeans::emmeans(model, ~ wt * hp, at = at))
                reference <- as.data.frame(emmeans::emmeans(ref, ~ wt * hp, at = at))
                near(estimates$emmean, reference$emmean)
                near(estimates$SE, reference$SE)
                near(estimates$df, reference$df)
                slopes <- as.data.frame(emmeans::emtrends(model, ~ hp, var = "wt", at = at))
                reference <- as.data.frame(emmeans::emtrends(ref, ~ hp, var = "wt", at = at))
                near(slopes$wt.trend, reference$wt.trend)
                near(slopes$SE, reference$SE)
            }
        }
    }
}

# The recovered predictors are the rows used to fit each stage. Their weights
# must match even when the public weights() accessor restores excluded rows.
if (requireNamespace("emmeans", quietly = TRUE)) {
    d$mpg[2L] <- NA
    d$w[4L] <- NA
    fit <- lmres(mpg ~ wt * hp, d, weights = w, centered = "wt",
                 residual_centering = TRUE, na.action = na.exclude)
    used <- complete.cases(d[c("mpg", "wt", "hp", "w")])
    for (stage in list(fit, fit$StepI, fit$Stepfin)) {
        recovered <- emmeans::recover_data(stage)
        stopifnot(identical(rownames(recovered), rownames(d)[used]),
                  identical(recovered[["(weights)"]], d$w[used]))
    }
}
