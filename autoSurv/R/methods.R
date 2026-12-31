#' @export
print.autoSurv <- function(x, ...) {
  m <- x$meta
  cat(sprintf(
    "autoSurv Joint Longitudinal-Survival Model (N = %d subjects, %d visits)\n",
    m$N, m$N_obs
  ))
  cat(sprintf(
    "  Biomarkers (M = %d): %s | Competing risks (K = %d) | Association: %s%s\n",
    m$M, paste(m$biomarkers, collapse = ", "), m$K_risk, x$association,
    if (x$slope_assoc) " + slope" else ""
  ))
  cat(sprintf(
    "  Log-likelihood: %.2f | lam_h0: %.3f | Converged: %s (%d iters, %.3f s)\n",
    x$loglik, x$lam_h0, x$converged, x$n_iter, x$elapsed
  ))
  cat("  Survival associations (alpha):\n")
  for (k in seq_len(m$K_risk)) {
    sk <- x$survival[[k]]
    if (x$slope_assoc) {
      cat(sprintf("    Risk %d: alpha_val = %.4f, alpha_slope = %.4f\n",
                  k, sk$alpha_val, sk$alpha_slope))
    } else {
      cat(sprintf("    Risk %d: alpha_val = %.4f\n", k, sk$alpha_val))
    }
  }
  invisible(x)
}

#' @export
summary.autoSurv <- function(object, se_type = c("sandwich", "observed"), ...) {
  se_type <- match.arg(se_type)
  ci <- confint.autoSurv(object, se_type = se_type)
  print(object)
  cat(sprintf("\nKey parameter estimates (%s SEs):\n", se_type))
  keep <- grepl("^(long:|surv:|alpha_|gamma)", ci$term)
  print(ci[keep, c("term", "estimate", "se", "lower", "upper", "p_value")],
        row.names = FALSE, digits = 4)
  invisible(ci)
}

#' Plot Joint Model Baseline Hazard or Association Effects
#'
#' Produces publication-ready `ggplot2` diagnostics for a fitted `"autoSurv"`
#' object: `"hazard"` plots piecewise baseline hazards across competing risks,
#' and `"forest"` plots survival & association log-hazard ratios with 95%
#' Huber-White sandwich CIs.
#'
#' @param x Fitted `"autoSurv"` object.
#' @param type `"forest"` (default) or `"hazard"`.
#' @param se_type `"sandwich"` or `"observed"`.
#' @param ... Unused.
#'
#' @return A `ggplot` object (requires `ggplot2`).
#' @example examples/plot.autoSurv.R
#' @export
plot.autoSurv <- function(x, type = c("forest", "hazard"),
                          se_type = c("sandwich", "observed"), ...) {
  type <- match.arg(type)
  se_type <- match.arg(se_type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 to plot autoSurv models.")
  }
  term <- estimate <- lower <- upper <- time <- hazard <- risk <- NULL
  if (type == "forest") {
    ci <- confint.autoSurv(x, se_type = se_type)
    ci <- ci[grepl("^(surv:|alpha_)", ci$term), , drop = FALSE]
    ci$term <- factor(ci$term, levels = rev(ci$term))
    ggplot2::ggplot(ci, ggplot2::aes(x = estimate, y = term)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = 0.2,
                             orientation = "y", colour = "#1f4e79", linewidth = 0.8) +
      ggplot2::geom_point(size = 2.8, colour = "#c0392b") +
      ggplot2::labs(x = "Log Hazard Ratio (95% CI)", y = NULL,
                    title = "autoSurv Survival & Biomarker Association Effects") +
      ggplot2::theme_minimal(base_size = 11)
  } else {
    knots <- x$knots
    mids <- 0.5 * (knots[-length(knots)] + knots[-1L])
    dfs <- lapply(seq_len(x$meta$K_risk), function(k) {
      data.frame(
        time = mids,
        hazard = x$survival[[k]]$h0,
        risk = paste0("Risk ", k),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, dfs)
    ggplot2::ggplot(df, ggplot2::aes(x = time, y = hazard, colour = risk)) +
      ggplot2::geom_step(linewidth = 1.0) +
      ggplot2::geom_point(size = 2.0) +
      ggplot2::labs(x = "Time", y = "Baseline hazard h0(t)", colour = "Event",
                    title = "Piecewise-Exponential Baseline Hazard") +
      ggplot2::theme_minimal(base_size = 11)
  }
}
