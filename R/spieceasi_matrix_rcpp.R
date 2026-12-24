# SPIEC-EASI Rcpp implementation
# Uses spieceasi_norm_cpp for fast CLR (C++ backend).

#' @useDynLib ggNetView, .registration = TRUE

# Local helpers (self-contained; single source of truth for the SpiecEasi path)
sparseiCov_local <- function(data, method, npn = FALSE, verbose = FALSE, cov.output = TRUE, ...) {
  if (npn) {
    data <- huge::huge.npn(data, verbose = verbose)
  }
  args <- list(...)
  method <- switch(method, glasso = "glasso", mb = "mb", stop("method not supported"))
  if (is.null(args$lambda.min.ratio)) {
    args$lambda.min.ratio <- 1e-3
  }
  do.call(
    huge::huge,
    c(args, list(x = data, method = method, verbose = verbose, cov.output = cov.output))
  )
}

check_stars_params_local <- function(args = list()) {
  if (!inherits(args, "list") || (length(args) > 0 && is.null(names(args))) || any("" %in% names(args))) {
    stop("stars.params must be a named list")
  }
  allowed <- c("rep.num", "stars.thresh", "stars.subsample.ratio", "thresh")
  if (length(args) > 0) {
    extrargs <- setdiff(names(args), allowed)
    if (length(extrargs) > 0) {
      stop(sprintf("unrecognized arguments to 'stars.params': %s", paste(extrargs, collapse = ", ")))
    }
  }
  TRUE
}

get_opt_index_local <- function(fit) {
  if (!is.null(fit$select) && !is.null(fit$select$stars$opt.index)) {
    fit$select$stars$opt.index
  } else {
    length(fit$est$path)
  }
}

get_refit_local <- function(fit) {
  Matrix::drop0(fit$refit$stars)
}

get_opt_cov_local <- function(fit) {
  idx <- get_opt_index_local(fit)
  .ggnv_validate_glasso_matrix(Matrix::drop0(fit$est$cov[[idx]]), "covariance")
}

get_opt_icov_local <- function(fit) {
  idx <- get_opt_index_local(fit)
  .ggnv_validate_glasso_matrix(Matrix::drop0(fit$est$icov[[idx]]), "precision")
}

get_opt_beta_local <- function(fit) {
  idx <- get_opt_index_local(fit)
  Matrix::drop0(fit$est$beta[[idx]])
}

symBeta_local <- function(beta, mode = "maxabs") {
  t_beta <- Matrix::t
  if (nrow(beta) != ncol(beta)) {
    stop("expecting a square matrix")
  }
  if (mode == "ave") {
    symbeta <- (beta + t_beta(beta)) / 2
  } else if (mode == "maxabs") {
    upt <- Matrix::triu(beta)
    lot <- t_beta(Matrix::tril(beta))
    # Select a signed coefficient once. Only nonzero lower entries can
    # replace an upper entry. Opposite-sign ties still select the negative.
    idx <- Matrix::which(lot != 0)
    if (length(idx)) {
      lower <- lot[idx]
      upper <- upt[idx]
      take_lower <- abs(lower) > abs(upper) | (abs(lower) == abs(upper) & lower < upper)
      if (any(take_lower)) upt[idx[take_lower]] <- lower[take_lower]
    }
    symbeta <- upt + t_beta(upt)
  } else {
    stop("mode not recognized")
  }
  as(symbeta, "symmetricMatrix")
}

.ggnv_validate_glasso_matrix <- function(x, label) {
  m <- as.matrix(x)
  if (nrow(m) != ncol(m) || any(!is.finite(m)) || any(diag(m) <= 0)) {
    stop("The huge backend returned an invalid ", label,
         " matrix (finite entries and positive diagonal required). Check data and model convergence; try a larger lambda.", call. = FALSE)
  }
  if (max(abs(m - t(m))) > 1e-8 * max(1, max(abs(m)))) {
    stop("The huge backend returned a materially asymmetric ", label,
         " matrix. Check model convergence; try a larger lambda or lambda.min.ratio before interpreting this fit.", call. = FALSE)
  }
  x
}

precision_to_partial_corr <- function(theta) {
  theta <- as.matrix(.ggnv_validate_glasso_matrix(theta, "precision"))
  d <- sqrt(diag(theta))
  pcor <- -theta / outer(d, d)
  diag(pcor) <- 1
  storage.mode(pcor) <- "double"
  pcor
}


#' SPIEC-EASI fit (Rcpp-accelerated CLR)
#'
#' Fits the SpiecEasi model using fast C++ CLR transformation.
#' @details \code{lambda.log} is a reserved legacy argument retained for call
#'   compatibility. It has no effect: the \code{huge} backend generates its
#'   own logarithmically spaced path; supply explicit \code{lambda} values
#'   through \code{...} to control the path. Explicit \code{lambda} is
#'   forwarded by its full name rather than partially matching this reserved
#'   argument. Only StARS selection is supported.
#' @keywords internal
spieceasi_fit_rcpp <- function(
  data,
  method = "glasso",
  sel.criterion = "stars",
  verbose = TRUE,
  pulsar.select = TRUE,
  pulsar.params = list(),
  stars.params = list(),
  lambda.log = TRUE,
  ...
) {
  args <- list(...)
  # Recover the original argument names before R's partial matching binds
  # `lambda` to the reserved `lambda.log`. A dots-only signature also expands
  # a forwarding caller's ... while preserving the original names.
  original_args <- match.call(definition = function(...) NULL,
                              call = sys.call(), expand.dots = FALSE)$...
  if ("lambda" %in% names(original_args) &&
      !"lambda.log" %in% names(original_args)) {
    args$lambda <- lambda.log
  }
  if (!is.matrix(data)) {
    data <- as.matrix(data)
  }
  .ggnv_validate_counts(data)

  if (method %in% c("glasso", "mb")) {
    X <- spieceasi_norm_cpp(data)
    rownames(X) <- colnames(data)
    colnames(X) <- rownames(data)
    args$method <- method
  } else {
    stop("standalone script currently supports only method = 'glasso' or 'mb'")
  }

  if (is.null(args[["lambda"]])) {
    if (is.null(args[["lambda.min.ratio"]])) {
      args$lambda.min.ratio <- 1e-3
    }
    if (is.null(args[["nlambda"]])) {
      args$nlambda <- 20
    }
  }

  stars.params <- c(stars.params, pulsar.params)

  if (!is.null(stars.params[["data"]])) {
    stop("supply data directly to spieceasi_fit_rcpp, not stars.params")
  }
  if (!is.null(stars.params[["criterion"]])) {
    stop("supply sel.criterion directly to spieceasi_fit_rcpp, not stars.params")
  }

  if (isTRUE(pulsar.select)) {
    if (!isTRUE(sel.criterion == "stars")) {
      stop("Only sel.criterion = 'stars' is supported by the huge backend; 'bstars' (B-StARS) is not supported.", call. = FALSE)
    }
    check_stars_params_local(stars.params)
    stars.thresh <- if (!is.null(stars.params[["stars.thresh"]])) stars.params[["stars.thresh"]] else if (!is.null(stars.params[["thresh"]])) stars.params[["thresh"]] else 0.05
    rep.num <- if (!is.null(stars.params[["rep.num"]])) as.integer(stars.params[["rep.num"]]) else 50L
    stars.subsample.ratio <- stars.params[["stars.subsample.ratio"]]

    if (verbose) {
      message("Applying data transformations (Rcpp) and selecting model with StARS (huge)...")
    }
    est <- do.call(
      huge::huge,
      c(list(x = t(X), verbose = verbose, cov.output = TRUE), args)
    )
    select_args <- list(
      est = est,
      criterion = "stars",
      stars.thresh = stars.thresh,
      rep.num = rep.num,
      verbose = verbose
    )
    if (!is.null(stars.subsample.ratio)) {
      select_args$stars.subsample.ratio <- stars.subsample.ratio
    }
    select_obj <- do.call(huge::huge.select, select_args)
    fit <- list(
      est = select_obj,
      refit = list(stars = select_obj$refit),
      select = list(stars = list(opt.index = select_obj$opt.index, merge = select_obj$merge)),
      lambda = select_obj$lambda
    )
    class(fit) <- "standalone_spieceasi_fit"
  } else {
    est <- do.call(sparseiCov_local, c(list(data = t(X)), args))
    fit <- list(
      est = est,
      refit = list(stars = est$path[[length(est$path)]]),
      select = NULL,
      lambda = est$lambda
    )
    class(fit) <- "standalone_spieceasi_fit"
  }

  fit$lambda <- fit$est$lambda
  fit
}


#' SPIEC-EASI matrix (Rcpp implementation)
#'
#' Fast C++-accelerated SPIEC-EASI. Uses Rcpp for CLR transformation;
#' Uses \code{huge} for estimation and \code{huge.select} for StARS model selection. Input: samples x taxa matrix.
#'
#' @param data Numeric matrix of finite, nonnegative values. Rows = samples,
#'   columns = taxa (ASVs/OTUs); at least two rows and two columns are required.
#' @param method Character. "glasso" or "mb".
#' @param output Character. One of "partial_correlation", "adjacency", "covariance",
#'   "correlation", "precision", "beta", "stability".
#' @param ... Passed to \code{spieceasi_fit_rcpp} (e.g. \code{pulsar.select},
#'   \code{pulsar.params} or \code{stars.params}, \code{verbose}).
#'
#' @return Matrix as requested by \code{output}. Materially asymmetric or
#'   invalid covariance/precision estimates from the backend raise an error
#'   with model-convergence guidance before they are returned or converted.
#' @export
#'
#' @examples
#' \dontrun{
#' pcor_mat <- spieceasi_matrix_rcpp(asv_mat, method = "glasso", output = "partial_correlation")
#' adj_mat  <- spieceasi_matrix_rcpp(asv_mat, method = "glasso", output = "adjacency")
#' }
spieceasi_matrix_rcpp <- function(
  data,
  method = "glasso",
  output = c("partial_correlation", "adjacency", "covariance", "correlation", "precision", "beta", "stability"),
  ...
) {
  output <- match.arg(output)
  fit <- spieceasi_fit_rcpp(data = data, method = method, ...)

  if (output == "adjacency") {
    out <- as.matrix(get_refit_local(fit)) * 1
    dimnames(out) <- list(colnames(data), colnames(data))
    return(out)
  }
  if (output == "stability") {
    if (is.null(fit$select)) {
      stop("stability matrix requires pulsar.select = TRUE")
    }
    idx <- get_opt_index_local(fit)
    out <- as.matrix(Matrix::drop0(fit$select$stars$merge[[idx]]))
    dimnames(out) <- list(colnames(data), colnames(data))
    return(out)
  }
  if (method == "glasso") {
    if (output == "covariance") {
      out <- as.matrix(get_opt_cov_local(fit))
      dimnames(out) <- list(colnames(data), colnames(data))
      return(out)
    }
    if (output == "correlation") {
      out <- cov2cor(as.matrix(get_opt_cov_local(fit)))
      dimnames(out) <- list(colnames(data), colnames(data))
      return(out)
    }
    if (output == "precision") {
      out <- as.matrix(get_opt_icov_local(fit))
      dimnames(out) <- list(colnames(data), colnames(data))
      return(out)
    }
    if (output == "partial_correlation") {
      out <- precision_to_partial_corr(get_opt_icov_local(fit))
      dimnames(out) <- list(colnames(data), colnames(data))
      return(out)
    }
  }
  if (method == "mb" && output == "beta") {
    out <- as.matrix(symBeta_local(get_opt_beta_local(fit), mode = "maxabs"))
    dimnames(out) <- list(colnames(data), colnames(data))
    return(out)
  }
  stop("requested output is not supported for this method")
}
