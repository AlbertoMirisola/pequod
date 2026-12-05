library(pequod)

data <- data.frame(y = mtcars$mpg, a = mtcars$wt, b = mtcars$hp,
                   w = mtcars$qsec, q = mtcars$disp, r = mtcars$drat)
maps <- list(
    c(a = "x", b = "x.extra", w = "xXextra", q = "q", r = "r"),
    c(a = "x.extra", b = "m.extra", w = "n.extra", q = "xXextra", r = "mXextra"),
    c(a = "xAXXb", b = "mCXXd", w = "nEXXf", q = "q", r = "r"),
    c(a = "a", b = "c", w = "d", q = "a.more", r = "c.more")
)

check_renamed_slopes <- function(data, three_way, centered = "none", coded = "none") {
    formula <- if (three_way) y ~ a * b * w + q + r + a:q
               else y ~ a * b + w + q + r + a:q
    reference <- simpleSlope(lmres(formula, data = data, centered = centered),
                             pred = "a", mod1 = "b",
                             mod2 = if (three_way) "w" else "none", coded = coded)
    for (map in maps) {
        renamed <- data
        names(renamed)[match(names(map), names(data))] <- unname(map)
        translate <- function(x) if (identical(x, "none")) x else unname(map[x])
        for (reverse in c(FALSE, TRUE)) {
            variables <- unname(map[if (three_way) c("a", "b", "w") else c("a", "b")])
            if (reverse) variables <- rev(variables)
            extra <- unname(map[if (three_way) c("q", "r") else c("w", "q", "r")])
            interaction <- unname(map[if (reverse) c("q", "a") else c("a", "q")])
            formula <- as.formula(paste("y ~", paste(variables, collapse = "*"), "+",
                                        paste(extra, collapse = "+"), "+",
                                        paste(interaction, collapse = ":")))
            result <- simpleSlope(lmres(formula, data = renamed, centered = translate(centered)),
                                  pred = map[["a"]], mod1 = map[["b"]],
                                  mod2 = if (three_way) map[["w"]] else "none",
                                  coded = translate(coded))
            stopifnot(identical(result$nomX, map[["a"]]))
            fields <- c("orde", "Df", "X_1L", "X_1H", "Points", "simple_slope",
                        if (three_way) "delta_slope" else "conf95")
            for (field in fields) {
                stopifnot(isTRUE(all.equal(unname(result[[field]]), unname(reference[[field]]),
                                          tolerance = 1e-8)))
            }
        }
    }
}

for (three_way in c(FALSE, TRUE)) {
    check_renamed_slopes(data, three_way)
    check_renamed_slopes(data, three_way, centered = c("a", "b", "w"))
    coded_data <- data
    coded_data$b <- ifelse(mtcars$am == 0, -1, 1)
    coded_data$w <- ifelse(mtcars$vs == 0, 1, 2)
    check_renamed_slopes(coded_data, three_way, coded = c("b", "w"))
}

expect_slope_error <- function(expr, expected) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(error, "error"),
              grepl(expected, conditionMessage(error), fixed = TRUE))
}

fit <- lmres(y ~ a * b * w, data = data)
for (role in c("pred", "mod1", "mod2")) {
    for (value in list("missing", "a.", "", NA_character_, character(0), c("a", "b"))) {
        args <- list(object = fit, pred = "a", mod1 = "b", mod2 = "w")
        args[role] <- list(value)
        expect_slope_error(do.call(simpleSlope, args), paste0("'", role, "'"))
    }
}
expect_slope_error(simpleSlope(fit, pred = "a", mod1 = "a"), "distinct variables")
expect_slope_error(simpleSlope(fit, pred = "a", mod1 = "b", mod2 = "b"), "distinct variables")
expect_slope_error(simpleSlope(fit, pred = "(Intercept)", mod1 = "b"), "'pred'")
expect_slope_error(simpleSlope(fit, pred = "a", mod1 = "b", mod2 = c("none", "w")), "'mod2'")

# A prefix must not silently select the only similarly named variable.
renamed <- data
names(renamed)[2] <- "x.extra"
fit_prefix <- lmres(y ~ x.extra * b * w, data = renamed)
expect_slope_error(simpleSlope(fit_prefix, pred = "x", mod1 = "b"), "'pred'")
expect_slope_error(simpleSlope(fit_prefix, pred = "b", mod1 = "x"), "'mod1'")
expect_slope_error(simpleSlope(fit_prefix, pred = "b", mod1 = "w", mod2 = "x"), "'mod2'")

# All requested main effects exist; identify the particular missing interaction.
no_pair <- lmres(y ~ a + b + w, data = data)
expect_slope_error(simpleSlope(no_pair, pred = "a", mod1 = "b"), "a:b")
missing_pair <- lmres(y ~ a + b + w + a:b + a:w + a:b:w, data = data)
expect_slope_error(simpleSlope(missing_pair, pred = "a", mod1 = "b", mod2 = "w"), "b:w")
no_triple <- lmres(y ~ a * b + a * w + b * w, data = data)
expect_slope_error(simpleSlope(no_triple, pred = "a", mod1 = "b", mod2 = "w"), "a:b:w")
