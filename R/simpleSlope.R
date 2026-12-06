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

simple.slope <- function(object, pred, mod1, mod2 = "none", 
	coded = "none") {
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
	ord <- mod2 == "none"
	selected <- c(pred, mod1, if (!ord) mod2)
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
	if (ord) {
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
	
	# Read moderator levels from the fitted design. Coefficient positions
	# match its columns for both intercept conventions.
	probe_levels <- function(position, variable) {
		values <- design[, position]
		if (variable %in% coded) {
			if (!is.null(weights)) values <- values[weights > 0]
			return(range(values))
		}
		lmres_mean(values, weights) + c(-1, 1) * lmres_sd(values, weights)
	}
	if (ord == TRUE) {
		
		nomX <- pred
		nomZ <- mod1
		nomY <- names(stats::model.frame(regr))[1L]
		
		
		x <- probe_levels(pos_pred, pred)
		z <- probe_levels(pos_mod, mod1)
		X_1L <- x[1L]
		X_1H <- x[2L]
		M_1L <- z[1L]
		M_1H <- z[2L]

		#loop per le matrici
		n <- 0
		i <- 0
		k <- 0
		matr <- 0
		slope <- 0
		slope_se <- 0
		t_num <- 0
		for (i in (1:length(x))) {
			for (k in 1:(length(z))) {
				n <- n + 1
				# matrice del y in funzione di x e z
				matr[n] <- (beta[[pos_pred]] + (beta[[posint2]] *
				z[k])) * x[i] + (intercept + (beta[[pos_mod]] *
				z[k]))
				# slope di x in funzione di z
				slope[k] <- (beta[[pos_pred]] + (beta[[posint2]] *
				z[k]))
				# errore standard delle slope
				slope_se[k] <- sqrt(macov[pos_pred, pos_pred] + 
				2 * z[k] * macov[pos_pred, posint2] + macov[posint2, 
				posint2] * (z[k]^2))
			}
		}
		
		# numeratore test t
		t_num <- slope
		
		#output matrice
		hmatr <- matrix(matr, ncol = 2)
		
		#output matrice
		if (nomZ %in% coded) {
			leg1 <- paste("Low", nomZ, "(", M_1L, ")")
			leg3 <- paste("High", nomZ, "(", M_1H, ")")
		}
		else {
			leg1 <- paste("Low", nomZ, "(-1 SD)")
			leg3 <- paste("High", nomZ, "(+1 SD)")
		}
		
		if (nomX %in% coded) {
			pr1 <- paste("Low", nomX, "(", X_1L, ")")
			pr3 <- paste("High", nomX, "(", X_1H, ")")
		}
		else {
			pr1 <- paste("Low", nomX, "(-1 SD)")
			pr3 <- paste("High", nomX, "(+1 SD)")
		}
		
		pr <- c(pr1, pr3)
		mo <- c(leg1, leg3)
		pmatr <- matrix(matr, ncol = 2, dimnames = list(mo, pr))
		t_value <- t_num/slope_se
		p_value <- 2 * pt(abs(t_value), df = df_t, lower.tail = FALSE)
		
		resu <- cbind(slope, slope_se, t_value, p_value)
		colnames(resu) <- c("simple slope", "standard error", 
			"t-value", "p.value")
		rownames(resu) <- mo
		
		
		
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
		rownames(int) <- nomZ
		
		orde <- 2
		
		
		pippo <- list(nomY = nomY, nomX = nomX, X_1L = X_1L, 
			X_1H = X_1H, orde = orde, Points = pmatr, simple_slope = resu, 
			conf95 = int, Df = df_t)
		if (!is.null(jn_status)) pippo$jn_status <- jn_status
	}
	
	
	
	
	if (ord == FALSE) {
		
		nomX <- pred
		nomZ <- mod1
		nomW <- mod2
		nomY <- names(stats::model.frame(regr))[1L]
		
		
		
		
		x <- probe_levels(pos_pred, pred)
		z <- probe_levels(pos_mod, mod1)
		w <- probe_levels(pos_mod1, mod2)
		X_1L <- x[1L]
		X_1H <- x[2L]
		M1_1L <- z[1L]
		M1_1H <- z[2L]
		M2_1L <- w[1L]
		M2_1H <- w[2L]

		#loop per le matrici
		n <- 0
		i <- 0
		k <- 0
		f <- 0
		matr <- 0
		slope <- 0
		slope_se <- 0
		t_num <- 0
		
		for (i in (1:length(x))) {
			for (k in 1:(length(z))) {
				for (f in 1:(length(w))) {
				n <- n + 1
				# matrice del y in funzione di x e z
				matr[n] <- (beta[[pos_pred]] + (beta[[pos_pred_mod1]] *
					z[k]) + (beta[[pos_pred_mod2]] * w[f]) +
					(beta[[pos_pred_mod1_mod2]] * w[f] *
					z[k])) * x[i] + intercept + (beta[[pos_mod]] *
					z[k]) + (beta[[pos_mod1]] * w[f]) +
					(beta[[pos_mod1_mod2]] * z[k] * w[f])
				slope[n] <- (beta[[pos_pred]] + (beta[[pos_pred_mod1]] *
					z[k]) + (beta[[pos_pred_mod2]] * w[f]) +
					(beta[[pos_pred_mod1_mod2]] * w[f] *
					z[k]))
				slope_se[n] <- sqrt(macov[pos_pred, pos_pred] + 
					macov[pos_pred_mod1, pos_pred_mod1] * (z[k]^2) + 
					macov[pos_pred_mod2, pos_pred_mod2] * (w[f]^2) + 
					macov[pos_pred_mod1_mod2, pos_pred_mod1_mod2] * 
					(z[k]^2) * (w[f]^2) + 2 * macov[pos_pred, 
					pos_pred_mod1] * z[k] + 2 * macov[pos_pred, 
					pos_pred_mod2] * w[f] + 2 * macov[pos_pred, 
					pos_pred_mod1_mod2] * z[k] * w[f] + 2 * macov[pos_pred_mod1, 
					pos_pred_mod2] * w[f] * z[k] + 2 * macov[pos_pred_mod1, 
					pos_pred_mod1_mod2] * (z[k]^2) * (w[f]) + 
					2 * macov[pos_pred_mod2, pos_pred_mod1_mod2] * 
					z[k] * (w[f]^2))
				}
			}
		}
		
		
		#punti simple slope differences
		b4 <- beta[[pos_pred_mod1]]
		b5 <- beta[[pos_pred_mod2]]
		b7 <- beta[[pos_pred_mod1_mod2]]
		s44 <- macov[pos_pred_mod1, pos_pred_mod1]
		s55 <- macov[pos_pred_mod2, pos_pred_mod2]
		s77 <- macov[pos_pred_mod1_mod2, pos_pred_mod1_mod2]
		s45 <- macov[pos_pred_mod1, pos_pred_mod2]
		s47 <- macov[pos_pred_mod1, pos_pred_mod1_mod2]
		s57 <- macov[pos_pred_mod2, pos_pred_mod1_mod2]
		ZH <- M1_1H
		ZL <- M1_1L
		WH <- M2_1H
		WL <- M2_1L
		
		d12 <- (b5 + b7 * ZH)/sqrt(s55 + (ZH^2) * s77 + 2 * ZH * 
			s57)
		
		d13 <- (b4 + b7 * WH)/sqrt(s44 + (WH^2) * s77 + 2 * WH * 
			s47)
		# Dawson & Richter (2006), Appendix, p. 926: WL and ZL are signed values.
		d24 <- (b4 + b7 * WL)/sqrt(s44 + (WL^2) * s77 + 2 * WL *
			s47)
		d34 <- (b5 + b7 * ZL)/sqrt(s55 + (ZL^2) * s77 + 2 * ZL *
			s57)
		d14 <- (b4 * (ZH - ZL) + b5 * (WH - WL) + b7 * (ZH * 
			WH - ZL * WL))/sqrt(((ZH - ZL)^2) * s44 + ((WH - 
			WL)^2) * s55 + ((ZH * WH - ZL * WL)^2) * s77 + 2 * 
			((ZH - ZL) * (WH - WL) * s45 + (ZH - ZL) * (ZH * 
				WH - ZL * WL) * s47 + (WH - WL) * (ZH * WH - 
				ZL * WL) * s57))
		d23 <- (b4 * (ZH - ZL) + b5 * (WL - WH) + b7 * (ZH * 
			WL - ZL * WH))/sqrt(((ZH - ZL)^2) * s44 + ((WL - 
			WH)^2) * s55 + ((ZH * WL - ZL * WH)^2) * s77 + 2 * 
			((ZH - ZL) * (WL - WH) * s45 + (ZH - ZL) * (ZH * 
				WL - ZL * WH) * s47 + (WL - WH) * (ZH * WL - 
				ZL * WH) * s57))
		
		#output matrice
		if (nomZ %in% coded) {
			leg1 <- paste("Low", nomZ, "(", M1_1L, ")")
			leg3 <- paste("High", nomZ, "(", M1_1H, ")")
		}
		else {
			leg1 <- paste("Low", nomZ, "(-1 SD)")
			leg3 <- paste("High", nomZ, "(+1 SD)")
		}
		
		if (nomW %in% coded) {
			legm1 <- paste("Low", nomW, "(", M2_1L, ")")
			legm3 <- paste("High", nomW, "(", M2_1H, ")")
		}
		else {
			legm1 <- paste("Low", nomW, "(-1 SD)")
			legm3 <- paste("High", nomW, "(+1 SD)")
		}
		
		if (nomX %in% coded) {
			pr1 <- paste("Low", nomX, "(", X_1L, ")")
			pr3 <- paste("High", nomX, "(", X_1H, ")")
		}
		else {
			pr1 <- paste("Low", nomX, "(-1 SD)")
			pr3 <- paste("High", nomX, "(+1 SD)")
		}
		
		r1 <- paste(leg1, ",", legm1, "[1]")
		r2 <- paste(leg1, ",", legm3, "[2]")
		r3 <- paste(leg3, ",", legm1, "[3]")
		r4 <- paste(leg3, ",", legm3, "[4]")
		
		
		
		pr <- c(pr1, pr3)
		mo <- c(r1, r2, r3, r4)
		pmatr <- matrix(matr, ncol = 2, dimnames = list(mo, pr))
		pslope <- matrix(slope[1:4], ncol = 1)
		pslope_se <- matrix(slope_se[1:4], ncol = 1)
		
		
		t_value <- pslope/pslope_se
		p_value <- 2 * pt(abs(t_value), df = df_t, lower.tail = FALSE)
		
		resu <- cbind(pslope, pslope_se, t_value, p_value)
		rownames(resu) <- mo
		colnames(resu) <- c("simple slope", "standard error", 
			"t-value", "p.value")
		
		
		
		#diff matr
		di12 <- paste(r4, " vs. ", r3)
		di13 <- paste(r4, " vs. ", r2)
		di24 <- paste(r3, " vs. ", r1)
		di34 <- paste(r2, " vs. ", r1)
		di14 <- paste(r4, " vs. ", r1)
		di23 <- paste(r3, " vs. ", r2)
		
		nomo <- c(di12, di13, di14, di24, di23, di34)
		
		difslo <- c(d12, d13, d14, d24, d23, d34)
		
		p_value1 <- 2 * pt(abs(difslo), df = df_t, lower.tail = FALSE)
		
		b_value <- p_value1 * 6
		maxx <- c(1, 1, 1, 1, 1, 1)
		bvalue1 <- ifelse(b_value >= maxx, maxx, b_value)
		madif <- cbind(difslo, p_value1, bvalue1)
		rownames(madif) <- nomo
		colnames(madif) <- c("t-value", "p.value", "    Bonferroni.p")
		
		
		
		orde <- 3
		
		pippo = list(nomY = nomY, nomX = nomX, X_1L = X_1L, X_1H = X_1H, 
			orde = orde, Points = pmatr, simple_slope = resu, 
			delta_slope = madif, Df = df_t)
		
	}
	
	return(pippo)
	
}


#########################################################
#                OBJECT simple.slope                    #
#########################################################


simpleSlope <- function(object, pred, mod1, mod2, 
	coded, ...) UseMethod("simpleSlope")

## simpleSlope default ################### 
simpleSlope.default <- function(object, pred, mod1, 
	mod2 = "none", coded = "none", ...) {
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
	est1 <- simple.slope(object, pred, mod1, mod2, coded)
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
	
	if (x$orde == 3) {
		
		cat("** Slope Difference Test (( df=", x$Df, "); Dawson & Richter, 2006) **\n")
		
		printCoefmat(x$delta_slope, P.values = TRUE, has.Pvalue = TRUE, 
			cs.ind = integer(0), tst.ind = 1, justify = "centre")
	}
	
}








