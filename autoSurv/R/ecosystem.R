# =============================================================================
# ecosystem.R — Standard stats S3 Methods + emmeans, marginaleffects, and
#               broom Interoperability for autoSurv Joint Models
# =============================================================================

#' @importFrom stats coef confint formula logLik model.frame nobs predict terms vcov
NULL

.onLoad <- function(libname, pkgname) {
  options(marginaleffects_model_classes = unique(c(
    getOption("marginaleffects_model_classes"), "autoSurv"
  )))
}

.surv_component_idx <- function(object, component = c("survival", "longitudinal", "all"),
                                risk = 1L, biomarker = 1L) {
  component <- match.arg(component)
  nm <- names(object$theta)
  if (component == "all") return(list(idx = seq_along(nm), clean_names = nm))
  if (component == "survival") {
    pref <- paste0("^surv:risk", as.integer(risk), ":")
    idx <- grep(pref, nm)
    return(list(idx = idx, clean_names = sub(pref, "", nm[idx])))
  }
  bm <- if (is.character(biomarker)) biomarker[1L] else object$meta$biomarkers[as.integer(biomarker[1L])]
  pref <- paste0("^long:", bm, ":")
  idx <- grep(pref, nm)
  list(idx = idx, clean_names = sub(pref, "", nm[idx]))
}

#' Standard Extractor & Prediction Methods for autoSurv
#'
#' @param object,x,formula A fitted \code{"autoSurv"} object.
#' @param component Submodel to extract: \code{"survival"} (default, log-hazard
#'   ratios), \code{"longitudinal"} (biomarker trajectory slopes), or
#'   \code{"all"} (full joint parameter vector).
#' @param risk Competing-risk index (default \code{1L}).
#' @param biomarker Longitudinal biomarker index or name (default \code{1L}).
#' @param type For \code{vcov()}: \code{"sandwich"} (default, patient-clustered
#'   Huber--White) or \code{"observed"} (Louis observed Fisher). For
#'   \code{predict()}: \code{"response"} (relative hazard / biomarker mean) or
#'   \code{"link"} (linear predictor).
#' @param newdata Optional data frame for \code{predict()}.
#' @param ... Further arguments.
#' @name autoSurv_extractors
#' @example examples/autoSurv_extractors.R
#' @export
coef.autoSurv <- function(object, component = c("survival", "longitudinal", "all"),
                          risk = 1L, biomarker = 1L, ...) {
  info <- .surv_component_idx(object, component = component, risk = risk, biomarker = biomarker)
  stats::setNames(as.numeric(object$theta[info$idx]), info$clean_names)
}

#' @rdname autoSurv_extractors
#' @export
vcov.autoSurv <- function(object, component = c("survival", "longitudinal", "all"),
                          type = c("sandwich", "observed"),
                          risk = 1L, biomarker = 1L, ...) {
  type <- match.arg(type)
  info <- .surv_component_idx(object, component = component, risk = risk, biomarker = biomarker)
  V_all <- if (type == "sandwich") object$vcov_sand else object$vcov_obs
  V <- V_all[info$idx, info$idx, drop = FALSE]
  dimnames(V) <- list(info$clean_names, info$clean_names)
  V
}

#' @rdname autoSurv_extractors
#' @export
predict.autoSurv <- function(object, newdata = NULL,
                             component = c("survival", "longitudinal"),
                             type = c("response", "link"),
                             risk = 1L, biomarker = 1L, ...) {
  component <- match.arg(component)
  type <- match.arg(type)
  b <- coef.autoSurv(object, component = component, risk = risk, biomarker = biomarker)
  df <- if (is.null(newdata)) {
    if (component == "survival") object$surv_frame else object$long_frame
  } else as.data.frame(newdata)
  if (is.null(df)) stop("Supply `newdata` for predict.autoSurv().", call. = FALSE)
  if (component == "survival") {
    Xm <- as.matrix(df[, names(b), drop = FALSE])
    eta <- as.numeric(Xm %*% b)
    return(if (type == "link") eta else exp(eta))
  }
  covs <- setdiff(names(b), "(Intercept)")
  Xm <- cbind(`(Intercept)` = 1.0, as.matrix(df[, covs, drop = FALSE]))
  as.numeric(Xm %*% b)
}

#' @rdname autoSurv_extractors
#' @export
nobs.autoSurv <- function(object, ...) as.integer(object$meta$N)

#' @rdname autoSurv_extractors
#' @export
logLik.autoSurv <- function(object, ...) {
  structure(as.numeric(object$loglik), nobs = as.integer(object$meta$N),
            df = as.integer(length(object$theta)), class = "logLik")
}

#' @rdname autoSurv_extractors
#' @export
formula.autoSurv <- function(x, component = c("survival", "longitudinal"), ...) {
  component <- match.arg(component)
  if (component == "survival") {
    rhs <- if (length(x$meta$surv_covariates)) paste(x$meta$surv_covariates, collapse = " + ") else "1"
    return(stats::as.formula(paste0(".autoSurv_y ~ 0 + ", rhs)))
  }
  covs <- setdiff(x$meta$long_col_names, "(Intercept)")
  rhs <- if (length(covs)) paste(covs, collapse = " + ") else "1"
  stats::as.formula(paste0(".autoSurv_y ~ ", rhs))
}

#' @rdname autoSurv_extractors
#' @export
terms.autoSurv <- function(x, component = c("survival", "longitudinal"), ...) {
  stats::delete.response(stats::terms(formula.autoSurv(x, component = component)))
}

#' @rdname autoSurv_extractors
#' @export
model.frame.autoSurv <- function(formula, component = c("survival", "longitudinal"), ...) {
  component <- match.arg(component)
  df <- if (component == "survival") formula$surv_frame else formula$long_frame
  if (is.null(df)) stop("Model frame not stored for component '", component, "'.", call. = FALSE)
  df
}

#' @rawNamespace S3method(emmeans::recover_data, autoSurv)
recover_data.autoSurv <- function(object, component = c("survival", "longitudinal"), data = NULL, ...) {
  component <- match.arg(component)
  if (is.null(data)) data <- model.frame.autoSurv(object, component = component)
  trms <- terms.autoSurv(object, component = component)
  fcall <- call("joint_surv", formula = formula.autoSurv(object, component = component))
  emmeans::recover_data(fcall, trms, na.action = NULL, data = data, ...)
}

#' @rawNamespace S3method(emmeans::emm_basis, autoSurv)
emm_basis.autoSurv <- function(object, trms, xlev, grid,
                               component = c("survival", "longitudinal"),
                               risk = 1L, biomarker = 1L, vcov. = NULL, ...) {
  component <- match.arg(component)
  mf <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  X <- stats::model.matrix(trms, mf)
  bhat <- coef.autoSurv(object, component = component, risk = risk, biomarker = biomarker)
  V <- if (is.null(vcov.)) vcov.autoSurv(object, component = component, type = "sandwich", risk = risk, biomarker = biomarker)
       else if (is.function(vcov.)) vcov.(object) else as.matrix(vcov.)
  nbasis <- matrix(NA_real_, 1L, 1L)
  misc <- if (component == "survival") {
    list(tran = "log", inv.lbl = "hazard ratio")
  } else list()
  list(X = X, bhat = bhat, nbasis = nbasis, V = V,
       dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc)
}

#' @rawNamespace S3method(marginaleffects::get_coef, autoSurv)
get_coef.autoSurv <- function(model, component = "survival", risk = 1L, biomarker = 1L, ...) {
  coef.autoSurv(model, component = component, risk = risk, biomarker = biomarker)
}

#' @rawNamespace S3method(marginaleffects::set_coef, autoSurv)
set_coef.autoSurv <- function(model, coefs, component = "survival", risk = 1L, biomarker = 1L, ...) {
  out <- model
  info <- .surv_component_idx(out, component = component, risk = risk, biomarker = biomarker)
  cm <- intersect(info$clean_names, names(coefs))
  if (length(cm)) {
    pos <- match(cm, info$clean_names)
    out$theta[info$idx[pos]] <- coefs[cm]
  }
  out
}

#' @rawNamespace S3method(marginaleffects::get_vcov, autoSurv)
get_vcov.autoSurv <- function(model, vcov = NULL, component = "survival", risk = 1L, biomarker = 1L, ...) {
  if (is.character(vcov) && vcov %in% c("sandwich", "observed")) {
    return(vcov.autoSurv(model, component = component, type = vcov, risk = risk, biomarker = biomarker))
  }
  if (is.matrix(vcov)) return(vcov)
  vcov.autoSurv(model, component = component, type = "sandwich", risk = risk, biomarker = biomarker)
}

#' @rawNamespace S3method(marginaleffects::get_predict, autoSurv)
get_predict.autoSurv <- function(model, newdata, type = "response",
                                 component = "survival", risk = 1L, biomarker = 1L, ...) {
  if (is.null(type) || identical(type, "invlink(link)")) type <- "response"
  pv <- predict.autoSurv(model, newdata = newdata, component = component,
                         type = type, risk = risk, biomarker = biomarker)
  data.frame(rowid = seq_len(nrow(newdata)), estimate = as.numeric(pv), stringsAsFactors = FALSE)
}

#' @rawNamespace S3method(insight::get_data, autoSurv)
get_data.autoSurv <- function(x, component = "survival", ...) {
  if (component == "survival" && !is.null(x$surv_frame)) return(x$surv_frame)
  if (!is.null(x$long_frame)) return(x$long_frame)
  NULL
}

.surv_effects_sources <- function(mod, component = c("survival", "longitudinal"),
                                  risk = 1L, biomarker = 1L, vcov_type = "sandwich") {
  component <- match.arg(component)
  f_eff <- formula.autoSurv(mod, component = component)
  df_eff <- as.data.frame(model.frame.autoSurv(mod, component = component))
  df_eff$.autoSurv_y <- rep(1.0, nrow(df_eff))
  fam_eff <- if (component == "survival") stats::quasipoisson("log") else stats::gaussian("identity")
  cl <- call("glm", formula = f_eff, data = df_eff, family = fam_eff)
  list(
    formula = f_eff,
    call = cl,
    family = fam_eff,
    coefficients = coef.autoSurv(mod, component = component, risk = risk, biomarker = biomarker),
    vcov = as.matrix(vcov.autoSurv(mod, component = component, type = vcov_type,
                                   risk = risk, biomarker = biomarker))
  )
}

#' @rawNamespace S3method(effects::effSources, autoSurv)
effSources.autoSurv <- function(mod) {
  .surv_effects_sources(mod, component = "survival")
}

#' @rawNamespace S3method(effects::Effect, autoSurv)
Effect.autoSurv <- function(focal.predictors, mod, component = c("survival", "longitudinal"),
                            risk = 1L, biomarker = 1L, vcov_type = "sandwich", ...) {
  component <- match.arg(component)
  src <- .surv_effects_sources(mod, component = component, risk = risk,
                               biomarker = biomarker, vcov_type = vcov_type)
  effects::Effect.default(focal.predictors, mod, ..., sources = src)
}

#' @rawNamespace S3method(generics::tidy, autoSurv)
tidy.autoSurv <- function(x, conf.int = FALSE, conf.level = 0.95, se_type = "sandwich", ...) {
  ci <- confint.autoSurv(x, level = conf.level, se_type = se_type)
  out <- data.frame(term = ci$term, estimate = ci$estimate, std.error = ci$se,
                    statistic = ci$z, p.value = ci$p_value, stringsAsFactors = FALSE)
  if (isTRUE(conf.int)) { out$conf.low <- ci$lower; out$conf.high <- ci$upper }
  out
}

#' @rawNamespace S3method(generics::glance, autoSurv)
glance.autoSurv <- function(x, ...) {
  ll <- logLik.autoSurv(x)
  data.frame(nobs = x$meta$N, visits = x$meta$N_obs, biomarkers = x$meta$M,
             logLik = as.numeric(ll), converged = x$converged, stringsAsFactors = FALSE)
}
