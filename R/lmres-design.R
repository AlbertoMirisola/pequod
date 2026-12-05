# Fit the actual matrix instead of presenting residualized columns to R as
# variables in a different formula. The original model supplies the terms,
# contrasts, levels and response; the QR and all inference use x.
lm_on_design <- function(template, x, weights) {
    y <- stats::model.response(template$model, "numeric")
    if (!ncol(x)) {
        fit <- list(coefficients = numeric(), residuals = y, fitted.values = 0 * y,
                    weights = weights, rank = 0L,
                    df.residual = if (is.null(weights)) length(y) else sum(weights > 0))
    } else {
        fit <- if (is.null(weights)) stats::lm.fit(x, y) else stats::lm.wfit(x, y, weights)
    }
    fields <- c("terms", "model", "contrasts", "xlevels", "na.action", "call")
    for (name in fields) fit[[name]] <- template[[name]]
    fit$x <- x
    class(fit) <- "lm"
    fit
}

lower_order_fit <- function(original, degree, weights) {
    full <- original$terms
    labels <- attr(full, "term.labels")[attr(full, "order") <= degree]
    # Build lower formulas from original terms (including factors and calls),
    # and keep the prediction expressions learned on the full training data,
    # e.g. the coefficients in poly(x, 2).
    rhs <- if (length(labels)) lapply(labels, str2lang) else list()
    if (!attr(full, "intercept")) rhs <- c(list(0), rhs)
    if (!length(rhs)) rhs <- list(1)
    rhs <- Reduce(function(a, b) call("+", a, b), rhs)
    formula <- as.formula(call("~", full[[2L]], rhs), env = environment(full))
    terms <- stats::terms(formula)
    variables <- as.list(attr(terms, "variables"))[-1L]
    old_variables <- as.list(attr(full, "variables"))[-1L]
    positions <- match(variables, old_variables)
    predvars <- as.list(attr(full, "predvars"))
    if (length(predvars)) {
        attr(terms, "predvars") <- as.call(c(list(quote(list)), predvars[positions + 1L]))
    }
    # model.frame() may already contain poly or other transformed columns.
    # Subset them by position rather than evaluating training transforms twice.
    if (!is.null(weights)) positions <- c(positions, ncol(original$model))
    frame <- original$model[positions]
    attr(frame, "na.action") <- original$na.action
    attr(terms, "dataClasses") <- attr(full, "dataClasses")[positions]
    attr(frame, "terms") <- terms
    contrasts <- original$contrasts[intersect(names(original$contrasts), names(frame))]
    x <- model.matrix(terms, frame, contrasts.arg = contrasts)
    template <- list(terms = terms, model = frame, contrasts = attr(x, "contrasts"),
                     xlevels = original$xlevels[intersect(names(original$xlevels), names(frame))],
                     na.action = original$na.action, call = original$call)
    lm_on_design(template, x, weights)
}

# Updating an unchanged stage refits it on the full hierarchy's complete
# cases. An explicitly changed stage formula requests a new final model.
update.lmres_stage <- function(object, formula., ..., evaluate = TRUE) {
    original <- object
    if (missing(formula.)) object$call <- object$hierarchy_call
    call <- stats::update.default(object, ..., evaluate = FALSE)
    if (!missing(formula.)) {
        call$formula <- stats::update.formula(stats::formula(original), formula.)
    }
    key <- if (missing(formula.)) object$stage else "Stepfin"
    call <- as.call(list(quote(`[[`), call, key))
    if (evaluate) eval(call, parent.frame()) else call
}
