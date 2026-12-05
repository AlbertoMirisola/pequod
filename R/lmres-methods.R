# Build the fitted basis for observations supplied on the original scale.
# The training terms carry R's predvars (e.g. for poly and splines), factor
# levels and contrasts. The means and projections always come from the fit.
lmres_new_design <- function(object, data, na.action) {
    recipe <- object$recipe
    # The model frame already contains the training transformations (including
    # poly columns). Its corresponding fitted basis is available directly.
    if (!is.null(attr(data, "terms")) && identical(data, object$model)) return(object$x)
    data <- as.data.frame(data)
    absent <- setdiff(recipe$input_names, names(data))
    if (length(absent)) {
        stop("Variables missing from newdata: ", paste(absent, collapse = ", "),
             call. = FALSE)
    }
    for (name in intersect(names(recipe$means), recipe$input_names)) {
        data[[name]] <- data[[name]] - recipe$means[[name]]
    }
    tt <- stats::delete.response(stats::terms(object))
    frame <- stats::model.frame(tt, data, na.action = na.action, xlev = object$xlevels)
    classes <- attr(tt, "dataClasses")
    if (!is.null(classes)) stats::.checkMFClasses(classes, frame)
    design <- model.matrix(tt, frame, contrasts.arg = object$contrasts)
    if (!identical(colnames(design), colnames(object$x))) {
        stop("New data did not reproduce the fitted model columns.", call. = FALSE)
    }
    for (projection in recipe$projections) {
        design[, projection$target] <- design[, projection$target, drop = FALSE] -
            design[, projection$parents, drop = FALSE] %*% projection$coefficients
    }
    design
}

model.matrix.lmres <- function(object, data, ..., na.action = stats::na.pass) {
    if (!is.null(object[["x", exact = TRUE]])) {
        if (missing(data) || is.null(data)) return(object$x)
        return(lmres_new_design(object, data, na.action))
    }
    # Older saved objects have a fitted stage but no reusable preprocessing.
    if (missing(data) || is.null(data)) return(model.matrix(object$Stepfin))
    stop("Refit this saved model with lmres() before supplying new data.", call. = FALSE)
}

model.matrix.lmres_stage <- model.matrix.lmres

# Compute on fitted rows before padding. In particular, predict.lm uses
# weights.default() for in-sample prediction intervals, which would otherwise
# expand weights before combining them with the variances of the fitted rows.
lmres_predict_training <- function(object, ...) {
    action <- object$na.action
    if (!inherits(action, "exclude")) return(stats::predict.lm(object, , ...))
    object$na.action <- NULL
    fitted_rows <- function(value) {
        if (is.numeric(value) && is.null(dim(value)) &&
            length(value) == NROW(object$residuals) + length(action)) {
            return(value[-as.integer(action)])
        }
        value
    }
    # Explicit variance/weight vectors may have been taken from the padded
    # output. Match the lm arguments first to preserve positional calls and
    # keep the vectors lazy when no prediction interval was requested.
    args <- as.list(substitute(list(...)))[-1L]
    supplied <- !vapply(args, identical, logical(1), y = quote(expr = ))
    args[supplied] <- lapply(which(supplied), function(i) as.name(paste0("..", i)))
    pred_call <- match.call(stats::predict.lm,
                            as.call(c(as.list(quote(stats::predict.lm(object, ))), args)))
    for (name in intersect(c("weights", "pred.var"), names(pred_call))) {
        pred_call[[name]] <- as.call(list(fitted_rows, pred_call[[name]]))
    }
    result <- eval(pred_call)
    if (!is.list(result)) return(stats::napredict(action, result))
    columns <- intersect(c("fit", "se.fit", "lwr", "upr"), names(result))
    result[columns] <- lapply(result[columns], stats::napredict, omit = action)
    result
}

# Give predict.lm one numeric block per original formula term. Its own
# model.matrix then reproduces our new-row design, including multi-column
# factor terms. Keeping the original QR, fitted design and term assignment
# also retains native intervals, rank checks and type = "terms" inference.
predict.lmres <- function(object, newdata, ..., na.action = stats::na.pass) {
    if (is.null(object$recipe)) {
        if (missing(newdata) || is.null(newdata)) return(stats::predict(object$Stepfin, ...))
        stop("Refit this saved model with lmres() before predicting new data.", call. = FALSE)
    }
    if (missing(newdata) || is.null(newdata)) return(lmres_predict_training(object, ...))

    data <- as.data.frame(newdata)
    X <- lmres_new_design(object, data, na.action)
    # Keep raw columns available for one-sided prediction-weight formulas,
    # aligned to the rows retained by the caller's na.action.
    data <- data[match(rownames(X), rownames(data)), , drop = FALSE]
    tt <- stats::terms(object)
    labels <- attr(tt, "term.labels")
    intercept <- as.logical(attr(tt, "intercept"))
    groups <- seq_along(labels)
    available <- make.unique(c(names(data), paste0(".pequod_term_", groups)))
    block_names <- available[length(data) + groups]
    assignment <- attr(X, "assign")
    for (i in groups) {
        data[[block_names[i]]] <- X[, assignment == i, drop = FALSE]
    }
    proxy_formula <- if (length(groups)) {
        stats::reformulate(block_names, intercept = intercept)
    } else if (intercept) ~1 else ~0
    object$terms <- stats::terms(proxy_formula)
    attr(object$terms, "term.labels") <- labels
    object$xlevels <- NULL
    object$contrasts <- NULL
    class(object) <- "lm"
    if (!length(labels)) return(lmres_predict_constant(object, data, ...))
    stats::predict.lm(object, newdata = data, ..., na.action = stats::na.pass)
}

# predict.lm uses the training row count for a model with no terms when
# allocating an empty term table or a rank-zero prediction variance. Give
# it the requested row count while preserving the original residual scale.
lmres_predict_constant <- function(object, data, se.fit = FALSE, scale = NULL, df = Inf, ...) {
    if (is.null(scale)) {
        df <- object$df.residual
        scale <- sqrt(stats::deviance(object) / df)
    }
    object$residuals <- numeric(nrow(data))
    stats::predict.lm(object, newdata = data, se.fit = se.fit, scale = scale, df = df, ...,
                      na.action = stats::na.pass)
}

predict.lmres_stage <- predict.lmres
