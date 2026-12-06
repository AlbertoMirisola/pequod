slope_product_model <- function(object) {
	if (!is.null(object[["raw.fit"]])) return(object[["raw.fit"]])
	if (inherits(object, "lm")) return(object)
	fit <- object$Stepfin
	if (identical(object[["residual_centering"]], FALSE)) return(fit)

	# Earlier versions stored only the fitted columns and the original call.
	# Rebuild products from the saved model frame; evaluating that call could
	# select different observations if the user's data have since changed.
	request <- object$call[["residual_centering"]]
	if (is.null(request) || identical(request, FALSE)) return(fit)
	frame <- fit$model
	ids <- names(frame)[-1L]
	interactions <- ids[grepl(".XX.", ids, fixed = TRUE)]
	changed <- FALSE
	for (name in interactions) {
		parts <- strsplit(name, ".XX.", fixed = TRUE)[[1L]]
		if (!all(parts %in% ids)) {
			stop("Cannot recover the interaction products from this saved model. ",
			     "Refit it with lmres() before using simpleSlope().", call. = FALSE)
		}
		product <- Reduce(`*`, frame[parts])
		if (!identical(as.numeric(frame[[name]]), as.numeric(product))) changed <- TRUE
		frame[[name]] <- product
	}
	if (!changed) return(fit)
	lm(stats::formula(fit), data = frame)
}

# For historical lmres objects the hierarchy stores each expanded product
# as a separate variable. Only that representation needs a name separator.
legacy_probe_lookup <- function(fit, design) {
    intercept <- attr(stats::terms(fit), "intercept") == 1L
    n <- ncol(design) - as.integer(intercept)
    labels <- c(if (intercept) "(Intercept)", names(fit$model)[1L + seq_len(n)])
    parts <- strsplit(labels, ".XX.", fixed = TRUE)
    unquote <- function(name) {
        if (startsWith(name, "`") && endsWith(name, "`")) as.character(str2lang(name)) else name
    }
    parts <- lapply(parts, function(x) vapply(x, unquote, "", USE.NAMES = FALSE))
    function(keys) {
        which(vapply(parts, function(x) length(x) == length(keys) && setequal(x, keys),
                     logical(1)) & labels != "(Intercept)")
    }
}

# Native lm terms identify the variables in a product even when an actual
# variable or factor level contains punctuation. The design labels distinguish
# contrast columns belonging to the same factor term; never split those labels.
native_probe_lookup <- function(fit, design) {
    terms <- stats::terms(fit)
    factors <- attr(terms, "factors")
    degree <- attr(terms, "order")
    assignment <- attr(design, "assign")
    labels <- colnames(design)
    variables <- as.list(attr(terms, "variables"))[-1L]
    main <- which(assignment %in% which(degree == 1L))
    rows <- vapply(assignment[main], function(i) which(factors[, i] != 0L), integer(1))
    main_names <- labels[main]
    for (i in seq_along(main)) {
        expr <- variables[[rows[i]]]
        if (is.symbol(expr) && main_names[i] == rownames(factors)[rows[i]]) {
            main_names[i] <- as.character(expr)
        }
    }

    function(keys) {
        if (length(keys) == 1L) return(main[main_names == keys])
        at <- match(keys, main_names)
        wanted <- rows[at]
        if (anyNA(wanted) || anyDuplicated(wanted)) return(integer())
        candidates <- which(degree == length(keys))
        term <- candidates[vapply(candidates, function(i) {
            setequal(which(factors[, i] != 0L), wanted)
        }, logical(1))]
        # model.matrix orders components according to their occurrence in the
        # terms variable list, including when a formula writes z:x after x+z.
        name <- paste(labels[main[at]][order(wanted)], collapse = ":")
        which(assignment %in% term & labels == name)
    }
}

# Every probed term contributes to the conditional slopes or the plotted
# surface. Its coordinate vector is estimable if it is orthogonal to the
# null space of the fitted design. Unrelated duplicate controls can remain.
check_probe_estimability <- function(fit, positions, labels) {
	rank <- fit$rank
	size <- length(coef(fit))
	if (rank == size) return(invisible(NULL))
	estimable <- rep(FALSE, length(positions))
	if (rank > 0L) {
		# The leading R rows span the row space in pivot order. Scale columns
		# so that the tolerance does not depend on a predictor's units.
		r <- qr.R(fit$qr)[seq_len(rank), , drop = FALSE]
		scales <- sqrt(colSums(r^2))
		scales[scales == 0] <- 1
		r <- sweep(r, 2L, scales, "/")
		null <- qr.Q(qr(t(r), LAPACK = TRUE), complete = TRUE)[,
			seq.int(rank + 1L, size), drop = FALSE]
		loadings <- null[match(positions, fit$qr$pivot), , drop = FALSE]
		estimable <- sqrt(rowSums(loadings^2)) <= fit$qr$tol
	}
	if (any(!estimable)) {
		stop("The requested slopes or plotted points are not estimable: ",
		     paste(labels[positions[!estimable]], collapse = ", "),
		     " are involved in a linear dependency.", call. = FALSE)
	}
}

probe_levels <- function(values, variable, coded, weights, multiples, argument, three_way) {
    if (variable %in% coded) {
        if (!is.null(weights)) values <- values[weights > 0]
        levels <- range(values)
        names(levels) <- paste(c("Low", "High"), variable, "(", levels, ")")
        return(levels)
    }

    if (!is.numeric(multiples) || !is.null(dim(multiples)) || !length(multiples) ||
        any(!is.finite(multiples)) || anyDuplicated(multiples)) {
        stop("'", argument, "' must be a non-empty numeric vector of distinct finite values.",
             call. = FALSE)
    }
    if (three_way && length(multiples) > 2L) {
        stop("For a three-way interaction, '", argument, "' accepts at most two values.",
             call. = FALSE)
    }
    multiples <- sort(as.numeric(multiples))
    levels <- lmres_mean(values, weights) + multiples * lmres_sd(values, weights)
    if (any(!is.finite(levels)) || anyDuplicated(levels)) {
        stop("The values in '", argument,
             "' must yield distinct finite levels on the fitted scale.", call. = FALSE)
    }
    text <- as.character(multiples)
    if (anyDuplicated(text)) text <- sprintf("%.17g", multiples)
    labels <- paste0(variable, " (", ifelse(multiples > 0, "+", ""), text, " SD)")
    if (length(levels) == 2L) labels <- paste(c("Low", "High"), labels)
    names(levels) <- labels
    levels
}

simple.slope <- function(object, pred, mod1, mod2 = "none", coded = "none",
                         mod1_sd = c(-1, 1), mod2_sd = c(-1, 1)) {
	# Probes are contrasts on ordinary products, including when Stepfin is
	# expressed using residualized interactions.
	regr <- slope_product_model(object)
	beta <- coef(regr)
	macov <- vcov(regr)
	design <- model.matrix(regr)
	weights <- regr[["weights"]]
	has_intercept <- attr(stats::terms(regr), "intercept") == 1L
	intercept <- if (has_intercept) unname(beta["(Intercept)"]) else 0
	df_t <- stats::df.residual(regr)
	nam <- colnames(design)
	lookup <- if (inherits(object, "lm") || !is.null(object[["raw.fit"]])) {
		native_probe_lookup(regr, design)
	} else {
		legacy_probe_lookup(regr, design)
	}
	check_name <- function(value, argument) {
		if (length(value) != 1L || is.na(value) || !nzchar(value)) {
			stop("'", argument, "' must be a single non-empty variable name.", call. = FALSE)
		}
	}
	check_name(pred, "pred")
	check_name(mod1, "mod1")
	check_name(mod2, "mod2")
	two_way <- mod2 == "none"
	selected <- c(pred, mod1, if (!two_way) mod2)
	if (anyDuplicated(selected)) {
		stop("The predictor and moderators must refer to distinct variables.", call. = FALSE)
	}
	find_variable <- function(value, argument) {
		position <- lookup(value)
		if (length(position) != 1L) {
			stop("Variable specified in '", argument,
				"' not found as a unique main effect in the model: ",
				encodeString(value, quote = '"'), ".", call. = FALSE)
		}
		position
	}
	find_interaction <- function(variables) {
		position <- lookup(variables)
		if (length(position) != 1L) {
			stop("Required interaction missing or ambiguous in the model: ",
				encodeString(paste(variables, collapse = ":"), quote = '"'),
				".", call. = FALSE)
		}
		position
	}
	pos_pred <- find_variable(pred, "pred")
	pos_mod <- find_variable(mod1, "mod1")
	required <- c(pos_pred, pos_mod)
	if (two_way) {
		posint2 <- find_interaction(c(pred, mod1))
		required <- c(required, posint2)
	} else {
		pos_mod1 <- find_variable(mod2, "mod2")
		pos_pred_mod1 <- find_interaction(c(pred, mod1))
		pos_pred_mod2 <- find_interaction(c(pred, mod2))
		pos_mod1_mod2 <- find_interaction(c(mod1, mod2))
		pos_pred_mod1_mod2 <- find_interaction(c(pred, mod1, mod2))
		required <- c(required, pos_mod1, pos_pred_mod1, pos_pred_mod2,
		              pos_mod1_mod2, pos_pred_mod1_mod2)
	}
	unknown <- Filter(function(name) is.na(name) || !nzchar(name) || !length(lookup(name)),
	                  setdiff(coded, "none"))
	if (length(unknown)) {
		stop(if (length(unknown) == 1L) "Unknown name" else "Unknown names",
		     " in 'coded': ", paste(encodeString(unknown, quote = '"'), collapse = ", "),
		     ". Use exact names of main effects or contrast columns.", call. = FALSE)
	}
	if (has_intercept) required <- c(match("(Intercept)", nam), required)
	check_probe_estimability(regr, required, nam)
	
    x <- probe_levels(design[, pos_pred], pred, coded, weights, c(-1, 1),
                      "pred", three_way = FALSE)
    z <- probe_levels(design[, pos_mod], mod1, coded, weights, mod1_sd,
                      "mod1_sd", three_way = !two_way)
    if (two_way) {
        levels <- cbind(z = unname(z))
        labels <- names(z)
        slope_terms <- c(pos_pred, posint2)
        slope_rows <- cbind(1, levels[, 1L])
        intercepts <- intercept + levels[, 1L] * beta[[pos_mod]]
    } else {
        w <- probe_levels(design[, pos_mod1], mod2, coded, weights, mod2_sd,
                          "mod2_sd", three_way = TRUE)
        # Keep the historical row order: the first moderator varies slowest.
        z <- rep(z, each = length(w))
        w <- rep(w, length.out = length(z))
        levels <- cbind(z = unname(z), w = unname(w))
        labels <- paste(names(z), ",", names(w), paste0("[", seq_along(z), "]"))
        zw <- levels[, 1L] * levels[, 2L]
        slope_terms <- c(pos_pred, pos_pred_mod1, pos_pred_mod2, pos_pred_mod1_mod2)
        slope_rows <- cbind(1, levels, zw)
        intercepts <- intercept + levels[, 1L] * beta[[pos_mod]] +
            levels[, 2L] * beta[[pos_mod1]] + zw * beta[[pos_mod1_mod2]]
    }
    dimnames(levels) <- list(labels, c(mod1, if (!two_way) mod2))

    # Each row specifies one conditional slope on the ordinary-product basis.
    # A Dawson-Richter contrast is the difference of two of those same rows.
    slope_beta <- beta[slope_terms]
    slope_cov <- macov[slope_terms, slope_terms, drop = FALSE]
    slope_tests <- function(rows) {
        estimate <- as.vector(rows %*% slope_beta)
        se <- sqrt(rowSums((rows %*% slope_cov) * rows))
        statistic <- estimate / se
        probability <- 2 * pt(abs(statistic), df = df_t, lower.tail = FALSE)
        cbind("simple slope" = estimate, "standard error" = se,
              "t-value" = statistic, "p.value" = probability)
    }
    slopes <- slope_tests(slope_rows)
    rownames(slopes) <- labels
    points <- outer(slopes[, 1L], unname(x)) + intercepts
    dimnames(points) <- list(labels, names(x))
    result <- list(nomY = names(stats::model.frame(regr))[1L], nomX = pred,
                   X_1L = unname(x[1L]), X_1H = unname(x[2L]),
                   orde = if (two_way) 2 else 3, Points = points, simple_slope = slopes)
    if (two_way) {
		# Bauer & Curran: use the same t reference as the simple slope tests.
		critical_t <- qt(0.975, df = df_t)
		a <- (critical_t^2) * (macov[posint2, posint2]) - ((beta[[posint2]])^2)
		b <- (critical_t^2) * (macov[pos_pred, posint2]) - ((beta[[posint2]]) *
			(beta[[pos_pred]]))
		co <- (critical_t^2) * (macov[pos_pred, pos_pred]) - ((beta[[pos_pred]])^2)
		
		
		
		del <- (b^2) - a * co
		jn_status <- NULL
		if (is.finite(del) && del < 0) {
			# Account for cancellation in the quadratic coefficients as well
			# as the discriminant. A near-zero negative value is uncertain.
			scale_a <- critical_t^2 * abs(macov[posint2, posint2]) + beta[[posint2]]^2
			scale_b <- critical_t^2 * abs(macov[pos_pred, posint2]) +
				abs(beta[[pos_pred]] * beta[[posint2]])
			scale_c <- critical_t^2 * abs(macov[pos_pred, pos_pred]) + beta[[pos_pred]]^2
			tolerance <- 64 * .Machine$double.eps * (scale_b^2 + scale_a * scale_c)
			jn_status <- if (is.finite(tolerance) && a > 0 && del < -tolerance) {
				"no_real_roots"
			} else "unavailable"
			int <- matrix(NA_real_, nrow = 1, ncol = 2)
		} else {
			x1 <- (-b - sqrt(del))/a
			x2 <- (-b + sqrt(del))/a
			int <- cbind(min(c(x1, x2)), max(c(x1, x2)))
		}
		colnames(int) <- c("lower CI", "upper CI")
		rownames(int) <- mod1
        result$conf95 <- int
        if (!is.null(jn_status)) result$jn_status <- jn_status
    } else {
        # The four-slope case retains the order and direction of the published
        # comparisons as reported by pequod. A single slope has no partner.
        pairs <- switch(as.character(nrow(slopes)),
                        "4" = cbind(c(4L, 4L, 4L, 3L, 3L, 2L),
                                    c(3L, 2L, 1L, 1L, 2L, 1L)),
                        "2" = cbind(2L, 1L),
                        "1" = matrix(integer(), nrow = 0L, ncol = 2L))
        first <- pairs[, 1L]
        second <- pairs[, 2L]
        differences <- slope_rows[first, , drop = FALSE] - slope_rows[second, , drop = FALSE]
        tests <- slope_tests(differences)
        p <- tests[, "p.value"]
        table <- cbind(tests[, c("t-value", "p.value"), drop = FALSE],
                       "    Bonferroni.p" = stats::p.adjust(p, method = "bonferroni",
                                                           n = nrow(pairs)))
        if (length(first)) rownames(table) <- paste(labels[first], " vs. ", labels[second])
        result$delta_slope <- table
    }
    result$Df <- df_t
    result$moderator_levels <- levels
    result
}


#########################################################
#                OBJECT simple.slope                    #
#########################################################


simpleSlope <- function(object, pred, mod1, mod2, coded,
                        mod1_sd = c(-1, 1), mod2_sd = c(-1, 1), ...) UseMethod("simpleSlope")

## simpleSlope default ################### 
simpleSlope.default <- function(object, pred, mod1, 
	mod2 = "none", coded = "none", mod1_sd = c(-1, 1), mod2_sd = c(-1, 1), ...) {
	if ((!inherits(object, "lmres") && !inherits(object, "lm")) ||
	    inherits(object, "glm") || inherits(object, "mlm")) {
		stop("simpleSlope() requires an lmres or univariate linear model.", call. = FALSE)
	}
	if (inherits(object, "lm") && !is.null(object[["offset"]])) {
		stop("Models with offsets are not supported by simpleSlope().", call. = FALSE)
	}
	pred <- as.character(pred)
	mod1 <- as.character(mod1)
	mod2 <- as.character(mod2)
	coded <- as.character(coded)
	est1 <- simple.slope(object, pred, mod1, mod2, coded, mod1_sd, mod2_sd)
	est1$call <- match.call()
	class(est1) <- "simpleSlope"
	est1
}

## print simpleSlope  ################### \t
print.simpleSlope <- function(x, ...) {
	cat("Simple Slope:\n")
	print(x$simple_slope)
	
}


#                OBJECT SUMMARY LMRES                   #
#########################################################

summary.simpleSlope <- function(object, ...) {
	
	
	## summary default ##
	
	if (object$orde == 2) {
		orde <- object$orde
		
		#Points
		Points <- object$Points
		Points <- round(Points, 4)
		
		
		#Simple slope
		simple_slope <- object$simple_slope
		simple_slope[, 1:3] <- round(simple_slope[, 1:3], 4)
		
		
		#Bauer & Curran
		conf95 <- object$conf95
		conf95 <- round(conf95, 4)
		
		#output list
		sout <- list(nomY = object$nomY, orde = orde, Points = Points, 
			simple_slope = simple_slope, conf95 = conf95, Df = object$Df)
		if (!is.null(object$jn_status)) sout$jn_status <- object$jn_status
	}
	
	if (object$orde == 3) {
		orde <- object$orde
		
		#Points
		Points <- object$Points
		Points <- round(Points, 4)
		
		
		#Simple slope
		simple_slope <- object$simple_slope
		simple_slope[, 1:3] <- round(simple_slope[, 1:3], 4)
		
		delta_slope <- object$delta_slope
		delta_slope[, 1] <- round(delta_slope[, 1], 4)
		
		#output list
		sout <- list(nomY = object$nomY, orde = orde, Points = Points, 
			simple_slope = simple_slope, delta_slope = delta_slope, 
			Df = object$Df)
		
	}
	
	sout$moderator_levels <- object$moderator_levels
	class(sout) <- "summary.simpleSlope"
	sout
}



# print summary.simpleSlope ################### 

print.summary.simpleSlope <- function(x, ...) {
	cat("\n")
	cat("** Estimated points of", x$nomY, " **\n")
	cat("\n")
	printCoefmat(x$Points, justify = "centre")
	cat("\n")
	cat("\n")
	cat("\n")
	cat("** Simple Slopes analysis ( df=", x$Df, ") **\n")
	cat("\n")
	printCoefmat(x$simple_slope, P.values = TRUE, has.Pvalue = TRUE, 
		justify = "centre", digits = 3)
	cat("\n")
	cat("\n")
	cat("\n")
	
	if (x$orde == 2) {
		
		cat("** Bauer & Curran 95% CI **\n")
		cat("\n")
		if (identical(x$jn_status, "no_real_roots")) {
			cat("No real Johnson-Neyman bounds: the conditional slope is not significant at the 0.05 level.\n")
		} else if (identical(x$jn_status, "unavailable")) {
			cat("Johnson-Neyman bounds could not be determined reliably.\n")
		} else {
			printCoefmat(x$conf95, justify = "centre")
		}
	}
	
	if (x$orde == 3 && nrow(x$delta_slope) > 0L) {
		
		cat("** Slope Difference Test (( df=", x$Df, "); Dawson & Richter, 2006) **\n")
		
		printCoefmat(x$delta_slope, P.values = TRUE, has.Pvalue = TRUE, 
			cs.ind = integer(0), tst.ind = 1, justify = "centre")
	}
	
}








