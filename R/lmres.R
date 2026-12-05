# Replace each product by its residual after projection onto the model's
# included lower-order terms involving only variables in that product. For a
# three-way term the two-way columns have already been residualized. Including
# exactly the fitted intercept convention preserves each stage's column space.
residualize_products <- function(design, assignment, term_order, factors,
                                 weights = NULL) {
    projections <- list()
    membership <- factors != 0
    active <- if (is.null(weights)) rep(TRUE, nrow(design)) else weights > 0
    norm_weights <- if (is.null(weights)) 1 else weights[active] / max(weights)
    for (degree in seq.int(2L, max(term_order))) {
        for (term in which(term_order == degree)) {
            outside <- !membership[, term]
            nested <- colSums(membership[outside, , drop = FALSE]) == 0
            parents <- which(nested & term_order < degree)
            lower <- assignment == 0L | assignment %in% parents
            product <- assignment == term
            if (any(lower) && any(product)) {
                products <- design[, product, drop = FALSE]
                parents_design <- design[, lower, drop = FALSE]
                projection <- if (is.null(weights)) {
                    stats::lm.fit(parents_design, products)
                } else {
                    stats::lm.wfit(parents_design, products, weights)
                }
                # Use the same pivot solution as predict.lm for aliased
                # auxiliary coefficients. Store the map, never refit on newdata.
                coefficients <- matrix(projection$coefficients, nrow = sum(lower),
                                       dimnames = list(colnames(parents_design), colnames(products)))
                coefficients[is.na(coefficients)] <- 0
                projections[[length(projections) + 1L]] <- list(
                    parents = colnames(parents_design), target = colnames(products),
                    coefficients = coefficients)
                residuals <- matrix(projection$residuals, nrow = nrow(design))
                # lm's QR tests independence against the norm of the original
                # column. Reusing an almost-zero residual as a new column
                # would instead test against the norm of its rounding error.
                for (j in seq_len(ncol(products))) {
                    column <- products[active, j]
                    scale <- max(abs(column))
                    if (scale == 0 || sum(norm_weights * (residuals[active, j] / scale)^2) <
                        projection$qr$tol^2 * sum(norm_weights * (column / scale)^2)) {
                        residuals[active, j] <- 0
                    }
                }
                design[, product] <- residuals
            }
        }
    }
    list(design = design, projections = projections)
}

stage_betas <- function(fit) {
    design <- model.matrix(fit)
    b <- coef(fit)
    predictor <- attr(design, "assign") != 0L
    beta <- b
    beta[!predictor] <- NA_real_
    # The historical beta vector leaves the intercept's NA entry unnamed.
    names(beta)[!predictor] <- ""
    if (any(predictor)) {
        weights <- fit[["weights"]]
        sx <- vapply(seq_len(ncol(design))[predictor],
                     function(i) lmres_sd(design[, i], weights), numeric(1L))
        beta[predictor] <- b[predictor] * sx / lmres_sd(fit$model[[1L]], weights)
    }
    beta
}

# lm evaluates its weights expression in the data/formula environment. Pass
# the already selected vector literally so columns with the same name as a
# local variable cannot shadow it, and '.' includes only user predictors.
lmres_lm <- function(formula, data, weights, na.action) {
    fit_call <- quote(stats::lm(formula, data = data))
    fit_call$weights <- weights
    # Leave an omitted policy to model.frame(), including its session default.
    # An explicit NULL is a distinct, valid request in lm().
    if (!missing(na.action)) fit_call$na.action <- quote(na.action)
    eval(fit_call)
}

preditt <- function(formula, data, residual_centering = FALSE, centered = "none",
                    weights = NULL, fit_call, na.action) {
    input <- data
    centers <- numeric()
    if (!"none" %in% centered) {
        absent <- centered[is.na(match(centered, names(data)))]
        if (length(absent)) {
            stop("Variables in 'centered' not found in 'data': ",
                 paste(encodeString(absent, quote = '"'), collapse = ", "),
                 call. = FALSE)
        }
        for (name in unique(centered)) {
            centers[name] <- lmres_mean(data[[name]], weights, na.rm = TRUE)
            data[[name]] <- data[[name]] - centers[[name]]
        }
    }

    # Use one complete-case sample and preserve lm's coding of factor levels.
    original <- lmres_lm(formula, data, weights, na.action)
    # weights() restores excluded rows. The design and auxiliary regressions
    # use only the rows actually fitted, including any with a zero weight.
    fit_weights <- original[["weights"]]
    if (!is.null(fit_weights) && !any(fit_weights > 0)) {
        stop("At least one complete observation must have positive 'weights'.",
             call. = FALSE)
    }
    terms <- original$terms
    if (length(attr(terms, "offset"))) {
        stop("Formula offsets are not supported by lmres().", call. = FALSE)
    }
    design <- model.matrix(original)
    assignment <- attr(design, "assign")
    term_order <- attr(terms, "order")
    order <- max(1L, term_order)
    if (order > 3L) {
        stop("Maximum supported interaction order is three.", call. = FALSE)
    }
    if (anyDuplicated(colnames(design))) {
        stop("The native model matrix must have unique column names.", call. = FALSE)
    }
    # Keep the original data units for extending the fit to new observations.
    kept <- match(rownames(original$model), rownames(input))
    fits <- vector("list", order)
    hierarchy <- list(regr.order = order, residual_centering = residual_centering)
    for (degree in seq_len(order)) {
        stage <- if (degree == order) "Stepfin" else c("StepI", "StepII")[degree]
        # All stages use the complete cases of the full model. In particular,
        # dropping a higher-order term must not bring observations back.
        product_fit <- if (degree == order) original else
            lower_order_fit(original, degree, fit_weights)
        x <- model.matrix(product_fit)
        projections <- list()
        stage_order <- attr(product_fit$terms, "order")
        project <- residual_centering && any(stage_order > 1L)
        if (project) {
            transformed <- residualize_products(x, attr(x, "assign"), stage_order,
                                                attr(product_fit$terms, "factors"), fit_weights)
            projections <- transformed$projections
            x <- transformed$design
        }
        fit <- if (length(projections)) lm_on_design(product_fit, x, fit_weights) else product_fit
        fit$x <- x
        fit$formula <- stats::formula(product_fit$terms)
        fit$call <- fit_call
        if (degree < order) fit$call$formula <- fit$formula
        fit$hierarchy_call <- fit_call
        fit$stage <- stage
        inputs <- intersect(all.vars(stats::delete.response(product_fit$terms)), names(input))
        fit$recipe <- list(means = centers, residual = residual_centering,
                           projections = projections, columns = colnames(x),
                           input_names = inputs, predictor_data = input[kept, inputs, drop = FALSE])
        if (project) {
            fit$raw.fit <- product_fit
        }
        class(fit) <- c("lmres_stage", "lm")
        fits[[degree]] <- fit
        hierarchy[[paste0("formula.", stage)]] <-
            paste(deparse(fit$formula, width.cutoff = 500L), collapse = " ")
        hierarchy[[paste0("beta.", stage)]] <- stage_betas(fit)
        hierarchy[[stage]] <- fit
    }
    if (order > 1L) hierarchy$F_change <- do.call(anova, fits)
    # The public object is the final fitted lm itself, with hierarchy and
    # moderation metadata added. All native QR, coefficient and model-frame
    # fields describe its fitted parameterization.
    fit <- fits[[order]]
    fit[names(hierarchy)] <- hierarchy
    class(fit) <- c("lmres", "lm")
    fit
}

lmres <- function(formula, data, residual_centering, centered, subset = NULL,
                  weights = NULL, na.action, ...) UseMethod("lmres")
	
 ## lmres default ################### 
lmres.default <- function(formula, data, residual_centering = FALSE, centered = "none",
                          subset = NULL, weights = NULL, na.action, ...) {
		fit_call <- match.call(expand.dots = FALSE)
		extra <- fit_call[["..."]]
		if (length(extra)) {
			labels <- paste0("<unnamed #", seq_along(extra), ">")
			arg_names <- names(extra)
			named <- nzchar(arg_names)
			labels[named] <- encodeString(arg_names[named], quote = "'")
			stop("Unsupported arguments to lmres(): ", paste(labels, collapse = ", "),
			     call. = FALSE)
		}
		formula <- as.formula(formula, env=parent.frame())
		data <- as.data.frame(data)
		w <- eval(substitute(weights), data, environment(formula))
		if (!is.null(w)) {
			if (!is.numeric(w) || !is.null(dim(w)) || length(w) != nrow(data)) {
				stop("'weights' must be a numeric vector with one value per row of 'data'.",
				     call. = FALSE)
			}
			# Use data-frame row indexing for character row names, duplicates
			# and missing indices, exactly as for the observation data.
			w <- data.frame(weight = as.numeric(w), row.names = rownames(data))
		}
		if(!missing(subset)){
			# Select original rows before centering or fitting any model.
			rows <- eval(substitute(subset), data, environment(formula))
			if(!is.null(rows)){
				data <- data[rows, , drop=FALSE]
				if (!is.null(w)) w <- w[rows, , drop=FALSE]
				if(nrow(data)==0L){
					stop("'subset' selects no observations.", call.=FALSE)
					}
				}
			}
		if (!is.null(w)) {
			w <- w$weight
			if (any(is.infinite(w)) || any(w < 0, na.rm = TRUE)) {
				stop("'weights' must be nonnegative and finite (or missing).", call. = FALSE)
			}
			if (!any(w > 0, na.rm = TRUE)) {
				stop("At least one selected observation must have positive 'weights'.", call. = FALSE)
			}
		}
		centered<-as.character(centered)
		residual_centering<-as.logical(residual_centering)
        fit_call[[1L]] <- quote(pequod::lmres)
        preditt(formula, data, residual_centering, centered, weights = w,
                fit_call = fit_call, na.action = na.action)
		}
	
 ## print lmres  ################### 	
	print.lmres <- function(x, ...){
		cat("Regression order: ", x$regr.order, "\n", sep = "")
		print_centering(centering(x))
		if (inherits(x, "lm")) NextMethod("print") else print(x$Stepfin, ...)
		invisible(x)
		}
	
	
	
	
	
	
	#########################################################
	#                OBJECT SUMMARY LMRES                   #
	#########################################################
	
lmres_coefficient_table <- function(fit, beta) {
    estimate <- coef(fit)
    se <- sqrt(diag(vcov(fit)))
    t_value <- estimate / se
    table <- cbind(Estimate = as.numeric(estimate), StdErr = se,
                   t.value = t_value, beta = as.numeric(beta),
                   p.value = 2 * pt(abs(t_value), df = stats::df.residual(fit),
                                    lower.tail = FALSE))
    rownames(table) <- names(estimate)
    table[, 1:4] <- round(table[, 1:4, drop = FALSE], 5)
    table
}

# A hierarchy may start with a null model when only interactions are requested.
lmres_f_statistic <- function(model_summary) {
    if (is.null(model_summary$fstatistic)) {
        return(c(value = NA_real_, numdf = NA_real_, dendf = NA_real_))
    }
    model_summary$fstatistic
}

summary.lmres <- function(object, type="default",...){
        has_intercept <- attr(stats::terms(object$Stepfin), "intercept") == 1L
		# Keep p-values and intermediate F statistics at full precision.
		# printCoefmat() formats p-values when the summary is printed.
		
		
  ## summary default ##
	
		if(type=="default"){
			type<-"default"
			mm<-object$Stepfin
	
	#formula
			formulafin<-object$formula.Stepfin
	
	
	#collinearity
			colli <- NULL
            if (has_intercept && length(attr(mm$terms, "term.labels")) > 1L &&
                !anyNA(coef(mm))) {
                # With grouped factor terms car returns a GVIF table.
                coll <- suppressMessages(vif(mm, type = "terms"))
                colli <- round(if (is.matrix(coll)) coll else
                               cbind(VIF = coll, Tolerance = 1 / coll), 4)
            }

	#coefficients
			TAB <- lmres_coefficient_table(mm, object$beta.Stepfin)

	#residuals
			w <- mm[["weights"]]
			r <- mm$residuals
			resi <- summary(if (is.null(w)) r else r[w > 0])
			if (!is.null(w)) resi["Mean"] <- lmres_mean(r, w)
			resi<-round(resi,4)

	#fstatistic
			su<-summary(mm)
			fstatistic <- lmres_f_statistic(su)

	#R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square<-su$r.squared
			adj.r.square<-su$adj.r.squared


	#output list
			res<-list(type=type, formulaf=formulafin, R=R, R_squared=R.square, Adjusted_R_squared=adj.r.square,
			fstatistic=fstatistic, residuals=resi,coefficients=TAB,collinearity=colli)
		}
		
			
 ## summary nested	##

	if(type=="nested"){
		regr.order=object$regr.order
		type<-"nested"
	
	
	# SUMMARY STEP I #
	
		if(regr.order==1){
			mm<-object$Stepfin
		
	#formula
			formula1<-as.formula(object$formula.Stepfin)
	
	#coefficients
			TAB <- lmres_coefficient_table(mm, object$beta.Stepfin)
	
			
	#fstatistic
			su<-summary(mm)
			fstatistic <- lmres_f_statistic(su)

	#R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square3<-su$r.squared
			adj.r.square<-su$adj.r.squared

			stat<-cbind(R, R.square3, adj.r.square, fstatistic[1],fstatistic[2], fstatistic[3],
			p.value=pf(fstatistic[1],fstatistic[2],fstatistic[3],lower.tail=FALSE))

			rownames(stat)<-"Model 1:"
	
	
			colnames(stat)<-c("R  ","R^2 "," Adj. R^2", "F  ","df1 ","df2 ","p.value")
			stat[,-ncol(stat)]<-round(stat[,-ncol(stat)],2)
	
	#output list
			res<-list(type=type, stat=stat, regr.order=regr.order, f1=formula1,  coefficients=TAB)
			}	
		
		
		
	# SUMMARY STEP II #
	
		if(regr.order==2){
			mm1<- object$StepI
			mm<-object$Stepfin
	
	#formula step I
			formula1<-as.formula(object$formula.StepI)
	#formula step II
			formulafin<-as.formula(object$formula.Stepfin)
		
	#coefficients step I
			TAB1 <- lmres_coefficient_table(mm1, object$beta.StepI)
	
			MODEL_1<-as.matrix(c(NA,NA,NA,NA,NA))
			MODEL_1<-t(MODEL_1)
			rownames(MODEL_1)="-- Model 1 --"
		
	#coefficients step II
			TAB <- lmres_coefficient_table(mm, object$beta.Stepfin)
	
			MODEL_2<-as.matrix(c(NA,NA,NA,NA,NA))
			MODEL_2<-t(MODEL_2)
			rownames(MODEL_2)="-- Model 2 --"
	
	# coefficients nested Tab
			TABgg<-rbind(MODEL_1,NA ,TAB1,NA,NA,MODEL_2,NA,TAB)
	
	
	#F_change
			F_change<-object$F_change
	
	
	#fstatistic step I
			su<-summary(mm1)
			fstatistic <- lmres_f_statistic(su)

	#step I: R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square<-su$r.squared
			adj.r.square<-su$adj.r.squared
			R1<-R.square
			Fs1<-cbind(R, R.square, adj.r.square,R1,fstatistic[1],fstatistic[2], fstatistic[3],
			p.value=pf(fstatistic[1],fstatistic[2],fstatistic[3],lower.tail=FALSE))

			rownames(Fs1)<-"Model 1"

	#fstatistic step II
			su<-summary(mm)
			fstatistic <- lmres_f_statistic(su)

	#step II: R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square3<-su$r.squared
			adj.r.square<-su$adj.r.squared
			R3<-R.square3-R.square
			Fs3<-cbind(R, R.square3, adj.r.square,R3,fstatistic[1],fstatistic[2], fstatistic[3],
			p.value=pf(fstatistic[1],fstatistic[2],fstatistic[3],lower.tail=FALSE))

			rownames(Fs3)<-"Model 2:"
	
			stat<-rbind(Fs1,Fs3)
			colnames(stat)<-c("R  ","R^2 "," Adj. R^2","  Diff.R^2","F  ","df1 ","df2 ","p.value")
			stat[,-ncol(stat)]<-round(stat[,-ncol(stat)],2)
		
		
	#output list
			res<-list(type=type, stat=stat, regr.order=regr.order, f1=formula1,f2=formulafin,F_change=F_change, coefficients=TABgg)
			}	
	
	
	
	
	# SUMMARY STEP III #
	
		if(regr.order==3){
			mm1<- object$StepI
			mm2<-object$StepII
			mm<-object$Stepfin
	
	#formula step I
			formula1<-as.formula(object$formula.StepI)
	#formula step II
			formula2<-as.formula(object$formula.StepII)
	#formula step III
			formulafin<-as.formula(object$formula.Stepfin)
		
		
		
	#coefficients step I
			TAB1 <- lmres_coefficient_table(mm1, object$beta.StepI)
	
			MODEL_1<-as.matrix(c(NA,NA,NA,NA,NA))
			MODEL_1<-t(MODEL_1)
			rownames(MODEL_1)="-- Model 1 --"
	
	#coefficients step II
			TAB2 <- lmres_coefficient_table(mm2, object$beta.StepII)
	
			MODEL_2<-as.matrix(c(NA,NA,NA,NA,NA))
			MODEL_2<-t(MODEL_2)
			rownames(MODEL_2)="-- Model 2 --"
		
	#coefficients step III
			TAB <- lmres_coefficient_table(mm, object$beta.Stepfin)
	
			MODEL_3<-as.matrix(c(NA,NA,NA,NA,NA))
			MODEL_3<-t(MODEL_3)
			rownames(MODEL_3)="-- Model 3 --"
	
	# coefficients nested Tab
			TABgg<-rbind(MODEL_1,NA ,TAB1,NA,NA,MODEL_2,NA,TAB2,NA,NA,MODEL_3,NA,TAB)
		
	
	#F_change
			F_change<-object$F_change
	
	
	
	#fstatistic step I
			su<-summary(mm1)
			fstatistic <- lmres_f_statistic(su)
			
			#step I: R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square<-su$r.squared
			adj.r.square<-su$adj.r.squared
			R1<-R.square
			Fs1<-cbind(R, R.square, adj.r.square,R1,fstatistic[1],fstatistic[2], fstatistic[3],
			p.value=pf(fstatistic[1],fstatistic[2],fstatistic[3],lower.tail=FALSE))
			rownames(Fs1)<-"Model 1"
			
	#fstatistic step II
			su<-summary(mm2)
			fstatistic <- lmres_f_statistic(su)
			
			#step II: R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square<-su$r.squared
			adj.r.square<-su$adj.r.squared
			R2<-R.square-R1
			Fs2<-cbind(R, R.square, adj.r.square,R2,fstatistic[1],fstatistic[2], fstatistic[3],
			p.value=pf(fstatistic[1],fstatistic[2],fstatistic[3],lower.tail=FALSE))
			rownames(Fs2)<-"Model 2"
	
	#fstatistic step III
			su<-summary(mm)
			fstatistic <- lmres_f_statistic(su)
			



	#step III: R, R square and adjusted R square
			R<-sqrt(su$r.squared)
			R.square3<-su$r.squared
			adj.r.square<-su$adj.r.squared
			R3<-R.square3-R.square
			Fs3<-cbind(R, R.square3, adj.r.square,R3,fstatistic[1],fstatistic[2], fstatistic[3],
			p.value=pf(fstatistic[1],fstatistic[2],fstatistic[3],lower.tail=FALSE))
			rownames(Fs3)<-"Model 3:"
	
			
			stat<-rbind(Fs1,Fs2,Fs3)
			colnames(stat)<-c("R  ","R^2 "," Adj. R^2","  Diff.R^2","F  ","df1 ","df2 ","p.value")
			stat[,-ncol(stat)]<-round(stat[,-ncol(stat)],2)
	
	
	
	#output list
			res<-list(type=type, stat=stat, regr.order=regr.order, f1=formula1,
			f2=formula2,f3=formulafin, F_change=F_change, coefficients=TABgg)
			}	
		}


		res$centering <- centering(object)
		if (!has_intercept) res$uncentered_r_squared <- TRUE
		class(res) <- "summary.lmres"
        if (type == "default") {
            # Preserve the moderation tables and expose standard lm statistics
            # such as sigma, df, cov.unscaled and r.squared to other methods.
            extra <- setdiff(names(su), names(res))
            res[extra] <- su[extra]
            class(res) <- c("summary.lmres", "summary.lm")
        }
		res
		}


 ## print lsummary.mres  ################### 

	print.summary.lmres <- function(x, ...){
        if (!is.null(x$centering)) print_centering(x$centering)
        if (isTRUE(x$uncentered_r_squared)) {
            cat("Model without intercept: R-squared is relative to zero.\n\n")
        }
		
	 # default print summary 	
		if(x$type=="default"){
			cat("Formula:\n")
			print(as.formula(x$formulaf))
			cat("\n")
			
			cat("Models\n")	
			Fs<-cbind(x$R, x$R_squared, x$Adjusted_R_squared,value=x$fstatistic[1],
			numdf=x$fstatistic[2], dendf=x$fstatistic[3],
			p.value=pf(x$fstatistic[1],x$fstatistic[2],x$fstatistic[3],lower.tail=FALSE))
			colnames(Fs)<-c("R  ","R^2 "," Adj. R^2","F  ","df1 ","df2 ","p.value")
			rownames(Fs)<-"Model"
			printCoefmat(Fs,P.values=TRUE, has.Pvalue=TRUE,justify="centre",digits=3)
			cat("\n")

			cat("Residuals\n")
			print(x$residuals)
			cat("\n")

			cat("Coefficients\n")
			if (nrow(x$coefficients)) printCoefmat(x$coefficients, P.values=TRUE, has.Pvalue=TRUE,na.print="")
			cat("\n")

			if (!is.null(x$collinearity)) {
                cat("Collinearity\n")
                printCoefmat(x$collinearity, na.print="")
            }
			cat("\n")
			}



  # nested print summary #
		if(x$type=="nested"){
			
	# models for regression order = 1	
			if(x$regr.order==1){
				cat("**Models**\n")	
				cat("\n")
				cat("Model 1: ")
				print(x$f1)
				cat("\n")
				cat("\n")
				}
	
	# models for regression order = 2	
			if(x$regr.order==2){
				cat("**Models**\n")	
				cat("\n")
				cat("Model 1: ")
				print(x$f1)
				cat("\n")
				cat("Model 2: ")
				print(x$f2)
				cat("\n")
				cat("\n")
				}
	# models for regression order = 3
			if(x$regr.order==3){
				cat("**Models**\n")	
				cat("\n")
				cat("Model 1: ")
				print(x$f1)
				cat("\n")
				cat("Model 2: ")
				print(x$f2)
				cat("\n")
				cat("Model 3: ")
				print(x$f3)
				cat("\n")
				cat("\n")	
				}


	# statistics
			cat("**Statistics**\n")
			cat("\n")	
			printCoefmat(x$stat,P.values=TRUE, has.Pvalue=TRUE,justify="centre")
			cat("\n")
			cat("\n")
			
	
	# F_change for regression order > 1
			if(x$regr.order>1){
				cat("**F change**\n")
				cat("\n")	
				Fs<-x$F_change
				printCoefmat(Fs,P.values=TRUE, has.Pvalue=TRUE,justify="centre",digits=3,na.print="")
				cat("\n")
				cat("\n")
				}


	# coefficients
			cat("**Coefficients**\n")
			cat("\n")
			if (nrow(x$coefficients)) printCoefmat(x$coefficients, P.values=TRUE, has.Pvalue=TRUE,na.print="")
			cat("\n")
	
		}
	}



