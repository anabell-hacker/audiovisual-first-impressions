# Reproduce the audiovisual analyses from Frontiers_model_data.csv.
#
# From the folder containing this script and the CSV:
#   Rscript --vanilla 02_Reproduce_Frontiers_Results.R
# Or in a fresh RStudio session with that folder as the working directory:
#   source("02_Reproduce_Frontiers_Results.R")
#
# Install the dependencies once if needed:
#   install.packages(c("lme4", "lmerTest", "ordinal", "irrNA", "ggplot2"))
#
# The CSV contains the final audiovisual scores and pre-standardised unimodal
# predictors. Do not reverse Neuroticism again or re-standardise the predictors.
# The unimodal ICCs, adjustment of unimodal means, original item scoring and
# reasons for missing judgements cannot be recovered from this export. The
# audiovisual ICCs computed here are for the exported ratings; some differ
# from the historical ICCs reported in the dissertation.

reproduce_frontiers <- function(
    csv = "Frontiers_model_data.csv", output_dir = "reproduction_results") {
  packages <- c("lme4", "lmerTest", "ordinal", "irrNA", "ggplot2")
  missing_packages <- packages[!vapply(
    packages, requireNamespace, logical(1), quietly = TRUE
  )]
  if (length(missing_packages)) {
    stop("Install the required R packages: ", paste(missing_packages, collapse = ", "))
  }
  if (!file.exists(csv)) {
    stop("CSV not found: ", csv, ". Working directory: ", getwd())
  }

  # 1. Read and validate the model input ---------------------------------------

  dimensions <- c("Attractiveness", "Likeability", "Openness",
                  "Conscientiousness", "Extraversion", "Agreeableness",
                  "Neuroticism")
  columns <- c("dimension", "rater_id", "pair_id", "face_id", "voice_id",
               "rating", "face_z", "voice_z")
  dat <- read.csv(csv, colClasses = c(rep("character", 5L), rep("numeric", 3L)))
  stopifnot(
    identical(names(dat), columns),
    !anyNA(dat),
    !anyDuplicated(dat[c("dimension", "rater_id", "pair_id")]),
    setequal(dat$dimension, dimensions),
    all(dat$rating %in% seq(1, 6, by = 0.5)),
    all(dat$rating[dat$dimension %in% dimensions[1:2]] %in% 1:6),
    all(is.finite(dat$face_z)),
    all(is.finite(dat$voice_z))
  )

  pair_key <- unique(dat[c("pair_id", "face_id", "voice_id")])
  stopifnot(
    nrow(pair_key) == 25L,
    !anyDuplicated(pair_key$pair_id),
    length(unique(pair_key$face_id)) == 5L,
    length(unique(pair_key$voice_id)) == 5L,
    !anyDuplicated(pair_key[c("face_id", "voice_id")])
  )
  dat$rater_id <- factor(dat$rater_id)
  stopifnot(nlevels(dat$rater_id) == 118L)
  by_dimension <- split(dat, factor(dat$dimension, levels = dimensions))
  for (d in by_dimension) {
    stopifnot(nrow(d) == 2826L, length(unique(d$rater_id)) == 118L,
              length(unique(d$pair_id)) == 25L)
    for (fields in list(c("face_id", "face_z"), c("voice_id", "voice_z"))) {
      scores <- unique(d[fields])
      stopifnot(nrow(scores) == 5L, !anyDuplicated(scores[[1L]]),
                abs(mean(scores[[2L]])) < 1e-8, abs(sd(scores[[2L]]) - 1) < 1e-8)
    }
  }

  # 2. Models and face-minus-voice contrasts ---------------------------------

  fit_lmm <- function(d, face_slope = TRUE, reml = TRUE,
                      quadratic_terms = character()) {
    random <- if (face_slope) {
      "(1 + face_z + voice_z || rater_id)"
    } else {
      "(1 + voice_z || rater_id)"
    }
    f <- reformulate(c("face_z", "voice_z", quadratic_terms, random), "rating")
    lmerTest::lmer(f, data = d, REML = reml, na.action = na.fail)
  }

  quadratic_terms <- c("I(face_z^2)", "I(voice_z^2)")
  fit_ordinal <- function(d, face_slope = TRUE, quadratic = FALSE) {
    message("  ", d$dimension[1L], if (quadratic) " (quadratic)")
    d$rating_ordered <- ordered(d$rating, levels = sort(unique(d$rating)))
    # Separate terms give an uncorrelated intercept and slopes, as with ||.
    random <- c("(1 | rater_id)", "(0 + voice_z | rater_id)")
    if (face_slope) random <- c(random, "(0 + face_z | rater_id)")
    fixed <- c("face_z", "voice_z", if (quadratic) quadratic_terms)
    f <- reformulate(c(fixed, random), "rating_ordered")
    model <- ordinal::clmm(f, data = d, link = "logit",
                           Hess = TRUE, nAGQ = 1L, na.action = na.fail)
    if (!isTRUE(model$optRes$convergence == 0L)) {
      stop("Ordinal optimiser did not converge: ", d$dimension[1L],
           if (quadratic) " (quadratic)", ". ", model$optRes$message)
    }
    model
  }

  # For nonlinear models, each contrast compares changes over the same
  # interval of the two predictors, with the other predictor held fixed.
  contrast_weights <- function(coef_names, from = 0, to = 1) {
    w <- setNames(numeric(length(coef_names)), coef_names)
    stopifnot(all(c("face_z", "voice_z") %in% coef_names))
    w[c("face_z", "voice_z")] <- c(1, -1) * (to - from)
    if (all(quadratic_terms %in% coef_names)) {
      w[quadratic_terms] <- c(1, -1) * (to^2 - from^2)
    }
    w
  }

  lmm_contrast <- function(model, from = 0, to = 1) {
    w <- contrast_weights(names(lme4::fixef(model)), from, to)
    x <- lmerTest::contest1D(model, L = unname(w), ddf = "Satterthwaite",
                             confint = TRUE, level = 0.95)
    data.frame(estimate = x$Estimate, se = x[["Std. Error"]], df = x$df,
               t = x[["t value"]], ci_low = x$lower, ci_high = x$upper,
               p = x[["Pr(>|t|)"]])
  }

  ordinal_contrast <- function(model, from = 0, to = 1) {
    b <- model$beta
    w <- contrast_weights(names(b), from, to)
    v <- vcov(model)[names(b), names(b), drop = FALSE]
    variance <- drop(crossprod(w, v %*% w))
    stopifnot(is.finite(variance), variance > 0)
    estimate <- sum(w * b)
    se <- sqrt(variance)
    z <- estimate / se
    data.frame(estimate = estimate, se = se, z = z,
               ci_low = estimate - qnorm(0.975) * se,
               ci_high = estimate + qnorm(0.975) * se,
               p = 2 * pnorm(-abs(z)))
  }

  # Each call adjusts one separate family of tests, not the confidence intervals.
  holm <- function(x) {
    x$p_holm <- p.adjust(x$p, method = "holm")
    x
  }

  message("Fitting linear mixed-effects models...")
  linear <- setNames(lapply(dimensions, function(key) {
    fit_lmm(by_dimension[[key]], face_slope = key != "Agreeableness")
  }), dimensions)
  # The full Agreeableness fit was singular in the original analysis.
  # Refit it for comparison; use only the reduced fit in the results table.
  agree_full <- fit_lmm(by_dimension[["Agreeableness"]])
  agree_models <- list(full = agree_full, reduced = linear[["Agreeableness"]])
  agree_comparison <- do.call(rbind, lapply(names(agree_models), function(key) {
    fit <- agree_models[[key]]
    data.frame(model = key, singular = lme4::isSingular(fit), lmm_contrast(fit))
  }))

  linear_table <- holm(do.call(rbind, lapply(dimensions, function(key) {
    fit <- linear[[key]]
    b <- lme4::fixef(fit)
    data.frame(dimension = key, b_face = unname(b["face_z"]),
               b_voice = unname(b["voice_z"]), lmm_contrast(fit))
  })))

  message("Fitting ordinal sensitivity models (this can take a few minutes)...")
  ordinal <- setNames(lapply(dimensions, function(key) {
    fit_ordinal(by_dimension[[key]], face_slope = key != "Agreeableness")
  }), dimensions)
  ordinal_table <- holm(do.call(rbind, lapply(dimensions, function(key) {
    fit <- ordinal[[key]]
    data.frame(dimension = key, b_face = unname(fit$beta["face_z"]),
               b_voice = unname(fit$beta["voice_z"]), ordinal_contrast(fit))
  })))

  # 3. Conscientiousness: ML model comparisons and interval contrasts ----------

  con <- by_dimension[["Conscientiousness"]]
  con_linear_ml <- fit_lmm(con, reml = FALSE)
  con_quad <- fit_lmm(con, reml = FALSE, quadratic_terms = quadratic_terms)
  con_face_only_quad <- fit_lmm(con, reml = FALSE, quadratic_terms = quadratic_terms[1L])
  con_voice_only_quad <- fit_lmm(con, reml = FALSE, quadratic_terms = quadratic_terms[2L])

  lrt_row <- function(smaller, comparison) {
    a <- anova(smaller, con_quad, refit = FALSE)
    data.frame(comparison = comparison, logLik_reduced = a$logLik[1L],
               logLik_full = a$logLik[2L], AIC_reduced = a$AIC[1L],
               AIC_full = a$AIC[2L], BIC_reduced = a$BIC[1L], BIC_full = a$BIC[2L],
               chisq = a$Chisq[2L], df = a$Df[2L], p = a[["Pr(>Chisq)"]][2L])
  }
  lrt_table <- rbind(
    lrt_row(con_linear_ml, "Both quadratic terms"),
    lrt_row(con_voice_only_quad, "Face quadratic term"),
    lrt_row(con_face_only_quad, "Voice quadratic term")
  )

  bounds <- lapply(con[c("face_z", "voice_z")], range)
  stopifnot(all(vapply(bounds, function(x) x[1L] <= -1 && x[2L] >= 1, logical(1))))
  intervals <- data.frame(from_z = c(-1, 0), to_z = c(0, 1))
  predict_modality <- function(model, modality, z) {
    newdata <- data.frame(face_z = rep(0, length(z)), voice_z = rep(0, length(z)))
    newdata[[modality]] <- z
    unname(predict(model, newdata = newdata, re.form = NA))
  }
  con_ordinal_quad <- fit_ordinal(con, quadratic = TRUE)
  con_linear_intervals <- holm(do.call(rbind, lapply(seq_len(nrow(intervals)), function(i) {
    x <- intervals$from_z[i]
    y <- intervals$to_z[i]
    data.frame(from_z = x, to_z = y,
               face_change = diff(predict_modality(con_quad, "face_z", c(x, y))),
               voice_change = diff(predict_modality(con_quad, "voice_z", c(x, y))),
               lmm_contrast(con_quad, x, y))
  })))
  con_ordinal_intervals <- holm(do.call(rbind, lapply(seq_len(nrow(intervals)), function(i) {
    x <- intervals$from_z[i]
    y <- intervals$to_z[i]
    data.frame(from_z = x, to_z = y, ordinal_contrast(con_ordinal_quad, x, y))
  })))

  compare_contrasts <- function(keys, lmm, ord) {
    data.frame(keys, lmm_estimate = lmm$estimate, lmm_ci_low = lmm$ci_low,
               lmm_ci_high = lmm$ci_high, lmm_p_holm = lmm$p_holm,
               ordinal_estimate = ord$estimate, ordinal_ci_low = ord$ci_low,
               ordinal_ci_high = ord$ci_high, ordinal_p_holm = ord$p_holm,
               same_direction = sign(lmm$estimate) == sign(ord$estimate))
  }
  sensitivity_table <- compare_contrasts(
    linear_table["dimension"], linear_table, ordinal_table
  )
  interval_table <- compare_contrasts(intervals, con_linear_intervals, con_ordinal_intervals)

  coefficient_table <- function(fit, model) {
    x <- coef(summary(fit, ddf = "Satterthwaite"))
    data.frame(model = model, term = rownames(x), estimate = x[, "Estimate"],
               se = x[, "Std. Error"], df = x[, "df"], t = x[, "t value"],
               p = x[, "Pr(>|t|)"], row.names = NULL)
  }
  linear_coefficients <- do.call(rbind, Map(coefficient_table, linear, dimensions))
  con_coefficients <- coefficient_table(con_quad, "Conscientiousness (quadratic ML)")

  # 4. Audiovisual interrater reliability -------------------------------------
  # Recompute ICC(A,k) on the exported scores. Empty pair-by-rater cells
  # are left as NA. The historical dissertation ICCs may use other inputs or
  # settings; these are not copied as if they were reproduced.

  icc_table <- do.call(rbind, lapply(dimensions, function(key) {
    d <- by_dimension[[key]]
    scores <- matrix(NA_real_, nrow = 25L, ncol = 118L,
                     dimnames = list(sort(pair_key$pair_id), levels(dat$rater_id)))
    scores[cbind(match(d$pair_id, rownames(scores)), as.integer(d$rater_id))] <- d$rating
    r <- irrNA::iccNA(scores, detail = FALSE)$ICCs["ICC(A,k)", ]
    data.frame(dimension = key, icc_from_export = unname(r[["ICC"]]),
               p = unname(r[["p-value"]]), ci_low = unname(r[["lower CI limit"]]),
               ci_high = unname(r[["upper CI limit"]]))
  }))
  # Reference values from the dissertation, not estimates from this script.
  icc_table$icc_dissertation_reported <- c(
    0.9838, 0.9668, 0.9610, 0.9104, 0.9849, 0.9494, 0.9636
  )
  icc_table$difference_from_reported <- icc_table$icc_from_export -
    icc_table$icc_dissertation_reported

  # 5. Numerical checks against the original R output -------------------------
  # Allow small differences between package versions/platforms. The ordinal
  # references below came from the original output rounded to four decimals.

  check <- function(label, actual, reference, tolerance) {
    difference <- abs(actual - reference)
    data.frame(check = label, max_abs_difference = max(difference),
               tolerance = tolerance,
               passed = all(is.finite(difference) & difference <= tolerance))
  }
  checks <- rbind(
    check("Seven LMM contrasts", linear_table$estimate,
          c(0.4464228, -0.2009955, -0.2169762, -0.1504966,
            -0.2508556, -0.2427130, -0.2734572), 0.0001),
    check("Seven LMM Holm p-values (log10)", log10(linear_table$p_holm),
          log10(c(4.416670e-19, 1.724926e-05, 3.346488e-06, 6.529459e-05,
                  5.761509e-06, 7.528297e-09, 2.982946e-07)), 0.005),
    check("Attractiveness confidence interval",
          c(linear_table$ci_low[1L], linear_table$ci_high[1L]),
          c(0.3597496, 0.5330960), 0.0001),
    check("Conscientiousness likelihood-ratio statistic", lrt_table$chisq[1L],
          54.454, 0.01),
    check("Conscientiousness LMM interval contrasts", con_linear_intervals$estimate,
          c(-0.2762466, -0.1271118), 0.0001),
    check("Conscientiousness LMM interval Holm p-values (log10)",
          log10(con_linear_intervals$p_holm), log10(c(3.957e-07, 8.274e-03)), 0.005),
    check("Seven ordinal contrasts", ordinal_table$estimate,
          c(1.2482, -0.5159, -0.4415, -0.3034, -0.5198, -0.4838, -0.5608), 0.002),
    check("Conscientiousness ordinal interval contrasts", con_ordinal_intervals$estimate,
          c(-0.6283, -0.2098), 0.002),
    check("Seven ordinal Holm p-values (log10)", log10(ordinal_table$p_holm),
          log10(c(2.149e-22, 4.620e-06, 4.536e-07, 3.125e-05,
                  7.112e-07, 1.363e-09, 9.760e-08)), 0.05),
    check("Conscientiousness ordinal interval Holm p-values (log10)",
          log10(con_ordinal_intervals$p_holm), log10(c(6.548e-09, 2.720e-02)), 0.05)
  )

  # 6. Write tables and figures -----------------------------------------------

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  tables <- list(
    linear_contrasts = linear_table, linear_fixed_effects = linear_coefficients,
    agreeableness_full_vs_reduced = agree_comparison,
    ordinal_contrasts = ordinal_table, ordinal_sensitivity_comparison = sensitivity_table,
    conscientiousness_likelihood_ratio_tests = lrt_table,
    conscientiousness_quadratic_fixed_effects = con_coefficients,
    conscientiousness_lmm_intervals = con_linear_intervals,
    conscientiousness_ordinal_intervals = con_ordinal_intervals,
    conscientiousness_sensitivity_comparison = interval_table,
    audiovisual_interrater_reliability = icc_table, numerical_checks = checks
  )
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  }

  plot_residuals <- function() {
    grDevices::pdf(file.path(output_dir, "residual_diagnostics.pdf"), width = 10, height = 4.8)
    on.exit(grDevices::dev.off())
    models <- c(linear, list("Conscientiousness (quadratic ML)" = con_quad))
    for (name in names(models)) {
      model <- models[[name]]
      r <- resid(model)
      graphics::par(mfrow = c(1, 2), oma = c(0, 0, 2, 0))
      graphics::plot(fitted(model), r, xlab = "Fitted values",
                     ylab = "Conditional residuals", main = "Residuals vs fitted",
                     pch = 16, col = grDevices::adjustcolor("black", alpha.f = 0.2))
      graphics::abline(h = 0, lty = 2)
      stats::qqnorm(r, main = "Normal Q-Q plot")
      stats::qqline(r)
      graphics::mtext(name, outer = TRUE, font = 2)
    }
  }
  plot_residuals()

  curve_values <- function(z, column, label) {
    data.frame(z = z, rating = predict_modality(con_quad, column, z), modality = label)
  }
  curves <- rbind(
    curve_values(seq(bounds$face_z[1L], bounds$face_z[2L], length.out = 200), "face_z", "Face"),
    curve_values(seq(bounds$voice_z[1L], bounds$voice_z[2L], length.out = 200), "voice_z", "Voice")
  )
  points <- rbind(curve_values(-1:1, "face_z", "Face"), curve_values(-1:1, "voice_z", "Voice"))
  p <- ggplot2::ggplot(curves, ggplot2::aes(z, rating, colour = modality, linetype = modality)) +
    ggplot2::geom_vline(xintercept = -1:1, colour = "grey85", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(data = points, size = 2.5) +
    ggplot2::scale_colour_manual(values = c(Face = "#0072B2", Voice = "#D55E00")) +
    ggplot2::scale_linetype_manual(values = c(Face = "solid", Voice = "dashed")) +
    ggplot2::scale_x_continuous(breaks = -1:1) +
    ggplot2::labs(x = "Standardised unimodal conscientiousness score (z)",
                  y = "Predicted audiovisual conscientiousness rating",
                  colour = NULL, linetype = NULL) +
    ggplot2::theme_classic(base_size = 12) + ggplot2::theme(legend.position = "top")
  ggplot2::ggsave(file.path(output_dir, "conscientiousness_curves.pdf"), plot = p,
                  width = 16, height = 11, units = "cm")
  ggplot2::ggsave(file.path(output_dir, "conscientiousness_curves.png"), plot = p,
                  width = 16, height = 11, units = "cm", dpi = 300)

  capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
  print(linear_table, row.names = FALSE)
  print(checks, row.names = FALSE)
  message("Audiovisual ICCs were recomputed from the exported ratings. ",
          "See audiovisual_interrater_reliability.csv for comparison with the historical ICCs.")
  message("Results written to: ", normalizePath(output_dir))
  if (!all(checks$passed)) {
    warning("Some estimates differ from the original output beyond tolerance. ",
            "See numerical_checks.csv and session_info.txt.", call. = FALSE)
  } else {
    message("All numerical checks against the original model output passed.")
  }
  invisible(tables)
}

# For use through Rscript, optional arguments are the CSV and output folder.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript script.R [input.csv] [output_folder]")
  do.call(reproduce_frontiers, as.list(args))
} else {
  reproduce_frontiers()
}
