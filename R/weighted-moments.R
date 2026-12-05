# The fitting code validates the full weight vector. For centering, omit
# missing weights and (when requested) missing values in the current column.
moment_rows <- function(x, weights, na.rm) {
    keep <- !is.na(weights) & weights > 0
    if (na.rm) keep <- keep & !is.na(x)
    keep
}

lmres_mean <- function(x, weights = NULL, na.rm = FALSE) {
    if (is.null(weights)) return(mean(x, na.rm = na.rm))
    keep <- moment_rows(x, weights, na.rm)
    x <- x[keep]
    w <- weights[keep]
    if (!length(w) || all(w == w[1L])) return(mean(x))
    stats::weighted.mean(x, w / max(w))
}

lmres_sd <- function(x, weights = NULL, na.rm = FALSE) {
    if (is.null(weights)) return(sd(x, na.rm = na.rm))
    keep <- moment_rows(x, weights, na.rm)
    x <- x[keep]
    w <- weights[keep]
    if (length(w) < 2L) return(NA_real_)
    if (all(w == w[1L])) return(sd(x))

    w <- w / max(w)
    p <- w / sum(w)
    center <- stats::weighted.mean(x, w)
    # sum(p * (1 - p)) equals 1 - sum(p^2). Sum the other weights
    # explicitly for the largest p to avoid cancellation when it is near 1.
    largest <- which.max(p)
    complement <- 1 - p
    complement[largest] <- sum(p[-largest])
    sqrt(sum(p * (x - center)^2) / sum(p * complement))
}
