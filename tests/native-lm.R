library(pequod)

near <- function(x, y) stopifnot(isTRUE(all.equal(unname(x), unname(y),
                                                  check.attributes = FALSE, tolerance = 1e-8)))
d <- transform(mtcars, w = 1 + cyl / 4)
d$hp[2] <- NA
rows <- d$cyl != 8
for (center in list("none", c("wt", "hp"))) {
    for (residual in c(FALSE, TRUE)) {
        fit <- lmres(mpg ~ wt * hp, d, centered = center, residual_centering = residual,
                     subset = rows, weights = w)
        stopifnot(identical(class(fit), c("lmres", "lm")), inherits(fit$StepI, "lm"),
                  identical(names(coef(fit)), c("(Intercept)", "wt", "hp", "wt:hp")),
                  identical(colnames(model.matrix(fit)), names(coef(fit))),
                  identical(rownames(vcov(fit)), names(coef(fit))),
                  identical(attr(terms(fit), "term.labels"), c("wt", "hp", "wt:hp")))
        info <- centering(fit)
        stopifnot(identical(info$residual_centering, residual))
        sample <- d[rows, ]
        if (identical(center, "none")) {
            stopifnot(identical(info$mean_centered, character()), length(info$means) == 0L)
        } else {
            means <- vapply(center, function(v) weighted.mean(sample[[v]], sample$w,
                                                              na.rm = TRUE), numeric(1L))
            stopifnot(identical(info$mean_centered, center))
            near(info$means, means)
            for (v in center) sample[[v]] <- sample[[v]] - means[[v]]
        }
        sample <- sample[complete.cases(sample[c("wt","hp")]), ]
        sample$product <- with(sample, wt * hp)
        if (residual) sample$product <- residuals(lm(product ~ wt + hp, sample, weights = w))
        reference <- lm(mpg ~ wt + hp + product, sample, weights = w)
        near(model.matrix(fit), model.matrix(reference))
        near(coef(fit), coef(reference))
        near(vcov(fit), vcov(reference))
        near(confint(fit), confint(reference))
        sm <- summary(fit)
        stopifnot(inherits(sm, "summary.lm"))
        near(sm$sigma, summary(reference)$sigma)
        near(vcov(sm), vcov(fit))
        near(fitted(fit), drop(model.matrix(fit) %*% coef(fit)))
        near(residuals(fit), residuals(reference))
        near(coef(update(fit)), coef(fit))
        near(fitted(update(fit$StepI)), fitted(fit$StepI))
        stopifnot(nobs(fit) == nobs(reference), df.residual(fit) == df.residual(reference),
                  identical(centering(unserialize(serialize(fit, NULL))), info))
        for (out in list(fit, summary(fit), summary(fit, type = "nested"))) {
            printed <- capture.output(print(out))
            stopifnot(any(grepl(paste("Residual-centered interactions:", if (residual) "yes" else "no"),
                                printed, fixed = TRUE)),
                      any(grepl(paste("Mean-centered predictors:",
                                      if (length(info$means)) "wt, hp" else "none"),
                                printed, fixed = TRUE)))
        }
    }
}
