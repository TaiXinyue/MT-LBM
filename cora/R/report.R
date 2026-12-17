# Public reporting uses only base/recommended R. One input row is the retained
# fit from one multi-start repetition. The workflow selects by its own objective.
make_report <- function(all, cfg, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  requested <- as.integer(cfg$repetitions)
  if (length(requested) != 1L || is.na(requested) || requested < 1L)
    stop("cfg$repetitions must be a positive integer.")
  starts_per_rep <- as.integer(cfg$n_starts)
  if (length(starts_per_rep) != 1L || is.na(starts_per_rep) || starts_per_rep < 1L)
    stop("cfg$n_starts must be a positive integer.")
  scope <- if (is.null(cfg$report_scope)) "all" else cfg$report_scope
  if (length(scope) != 1L || !scope %in% c("all", "bernoulli", "poisson"))
    stop("Unknown report_scope.")
  expected <- cc_method_table()
  if (scope != "all") expected <- expected[expected$family == scope, , drop = FALSE]
  all <- as.data.frame(all, stringsAsFactors = FALSE)
  required <- c("family", "method", "repetition", "success", "converged", "n_starts_requested", "n_starts_success")
  if (!nrow(all)) for (nm in setdiff(required, names(all))) all[[nm]] <- logical()
  if (!all(required %in% names(all))) stop("Report input lacks: ", paste(setdiff(required, names(all)), collapse = ", "))
  if (scope != "all") all <- all[all$family == scope, , drop = FALSE]
  key <- paste(all$family, all$method, sep = "|")
  expected_key <- paste(expected$family, expected$method, sep = "|")
  if (any(!key %in% expected_key)) stop("Unexpected family/method combination in report input.")
  if (anyNA(all$repetition) || any(!all$repetition %in% seq_len(requested)))
    stop("Report input has a repetition outside the requested range.")
  if (anyDuplicated(paste(key, all$repetition, sep = "|")))
    stop("Duplicate family/method/repetition rows: report requires exactly one retained fit per repetition.")
  if (anyNA(all$n_starts_requested) || any(all$n_starts_requested != starts_per_rep) ||
      anyNA(all$n_starts_success) || any(all$n_starts_success < 0L | all$n_starts_success > starts_per_rep) ||
      any(all$n_starts_success != floor(all$n_starts_success)))
    stop("Invalid complete-start counts in report input.")
  if (!"n_starts_recorded" %in% names(all)) all$n_starts_recorded <- all$n_starts_requested
  if (anyNA(all$n_starts_recorded) || any(all$n_starts_recorded < all$n_starts_success |
      all$n_starts_recorded > starts_per_rep | all$n_starts_recorded != floor(all$n_starts_recorded)))
    stop("Invalid recorded-start counts in report input.")
  if (any((all$success %in% TRUE) != (all$n_starts_success > 0L)))
    stop("Retained-fit success and complete-start counts disagree.")

  metrics <- c("ARI_row", "NMI_arithmetic", "ACC", "AA", "macro_F1", "used_K", "used_L",
               "row_tree_agreement", "col_tree_agreement", "initialization_sec", "fit_sec", "total_sec",
               "selected_initialization_sec", "selected_fit_sec", "selected_total_sec", "iterations")
  # Historical metric names are accepted without changing their numerical values.
  aliases <- list(row_tree_agreement = c("tree_agreement_row", "row_tree_agree"),
                  col_tree_agreement = c("tree_agreement_col", "col_tree_agree"))
  for (nm in names(aliases)) if (!nm %in% names(all)) {
    hit <- intersect(aliases[[nm]], names(all))
    if (length(hit)) all[[nm]] <- all[[hit[1L]]]
  }
  for (nm in setdiff(metrics, names(all))) all[[nm]] <- rep(NA_real_, nrow(all))
  mean_finite <- function(x) { x <- x[is.finite(x)]; if (length(x)) mean(x) else NA_real_ }
  sd_finite <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1L) stats::sd(x) else NA_real_ }
  write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
  metadata <- intersect(c("dataset", "min_df", "model_variant", "init_group", "K", "L", "kappa_X", "kappa_Z", "lambda_row", "lambda_col", "criterion_name"), names(all))
  rows <- lapply(seq_len(nrow(expected)), function(i) {
    d <- all[key == expected_key[i], , drop = FALSE]
    r <- expected[i, , drop = FALSE]
    for (nm in metadata) {
      v <- unique(d[[nm]][!is.na(d[[nm]])])
      if (length(v) > 1L) stop("Mixed ", nm, " settings within ", expected_key[i], ".")
      r[[nm]] <- if (length(v)) v[1L] else NA
    }
    ok <- d$success %in% TRUE
    r$n_requested <- requested
    r$n_records <- nrow(d)
    r$n_success <- sum(ok)
    r$n_failed <- sum(!ok)
    r$n_missing <- requested - nrow(d)
    r$n_starts_requested <- requested * starts_per_rep
    r$n_starts_recorded <- sum(d$n_starts_recorded)
    r$n_starts_success <- sum(d$n_starts_success)
    r$n_starts_failed <- r$n_starts_recorded - r$n_starts_success
    r$n_starts_missing <- r$n_starts_requested - r$n_starts_recorded
    r$n_repetitions_with_failed_starts <- sum(d$n_starts_success < d$n_starts_recorded)
    r$all_requested_starts_successful <- r$n_starts_success == r$n_starts_requested
    r$n_converged <- sum(ok & d$converged %in% TRUE)
    r$n_convergence_unknown <- sum(ok & is.na(d$converged))
    r$convergence_display <- if (r$n_success > 0L && r$n_convergence_unknown == r$n_success) "NA" else
      if (r$n_convergence_unknown > 0L) paste0(r$n_converged, " (+", r$n_convergence_unknown, " NA)") else as.character(r$n_converged)
    r$all_requested_successful <- r$n_success == requested
    r$all_requested_converged <- r$n_converged == requested
    r$status <- if (!r$all_requested_successful) "incomplete" else if (!r$all_requested_starts_successful)
      "complete_with_incomplete_start_budget" else if (r$n_convergence_unknown == requested)
      "complete_convergence_not_applicable" else if (r$all_requested_converged) "complete_converged" else "complete_with_nonconvergence"
    r$n_finite_criterion <- if ("selection_value" %in% names(d)) sum(ok & is.finite(d$selection_value)) else 0L
    r$all_successful_criteria_finite <- r$n_success > 0L && r$n_finite_criterion == r$n_success
    for (nm in metrics) {
      x <- d[[nm]][ok]
      r[[paste0(nm, "_n")]] <- sum(is.finite(x))
      r[[paste0(nm, "_mean")]] <- mean_finite(x)
      r[[paste0(nm, "_SD")]] <- sd_finite(x)
    }
    # Costs of failed attempts remain visible in addition to successful-run means.
    for (nm in c("initialization_sec", "fit_sec", "total_sec"))
      r[[paste0(nm, "_all_attempts_sum")]] <- if (any(is.finite(d[[nm]]))) sum(d[[nm]][is.finite(d[[nm]])]) else NA_real_
    r
  })
  summary <- do.call(rbind, rows)
  rownames(summary) <- NULL
  accuracy <- c("ARI_row", "NMI_arithmetic", "ACC", "AA", "macro_F1")
  for (nm in accuracy) {
    summary[[paste0(nm, "_best_B")]] <- FALSE
    summary[[paste0(nm, "_best_P")]] <- FALSE
    for (fam in c("bernoulli", "poisson")) {
      eligible <- summary$family == fam & summary$all_requested_successful & summary$all_requested_starts_successful &
        summary[[paste0(nm, "_n")]] == requested & is.finite(summary[[paste0(nm, "_mean")]])
      if ((scope != "all" && scope != fam) || !any(eligible)) next
      best <- max(summary[[paste0(nm, "_mean")]][eligible])
      ties <- eligible & abs(summary[[paste0(nm, "_mean")]] - best) <= 1e-12 * max(1, abs(best))
      ties[is.na(ties)] <- FALSE
      summary[[paste0(nm, if (fam == "bernoulli") "_best_B" else "_best_P")]] <- ties
    }
  }
  write_csv(summary, file.path(out, "mean_SD.csv"))

  formatted <- function(mu, sd, digits = 4L, tex = FALSE) {
    if (!is.finite(mu)) return(if (tex) "--" else "NA")
    s <- if (is.finite(sd)) formatC(sd, format = "f", digits = digits) else "NA"
    paste0(formatC(mu, format = "f", digits = digits), if (tex) "\\;(" else " (", s, ")")
  }
  table <- summary[intersect(c("family", "method", "kappa_X", "kappa_Z", "n_success", "n_requested", "n_starts_success", "n_starts_requested", "n_starts_recorded", "n_starts_failed", "n_starts_missing", "all_requested_starts_successful", "n_converged", "n_convergence_unknown", "convergence_display", "n_missing", "n_failed", "status", "all_requested_successful", "all_requested_converged"), names(summary))]
  display_metrics <- c(accuracy, "used_K", "used_L", "row_tree_agreement", "col_tree_agreement", "total_sec")
  for (nm in display_metrics) {
    digits <- if (nm %in% c("used_K", "used_L", "total_sec")) 2L else 4L
    table[[nm]] <- mapply(formatted, summary[[paste0(nm, "_mean")]], summary[[paste0(nm, "_SD")]], MoreArgs = list(digits = digits), USE.NAMES = FALSE)
    if (nm %in% accuracy) table[[paste0(nm, "_best_in")]] <- vapply(seq_len(nrow(summary)), function(i)
      paste(c(if (summary[[paste0(nm, "_best_B")]][i]) "B", if (summary[[paste0(nm, "_best_P")]][i]) "P"), collapse = ","), character(1))
  }
  write_csv(table, file.path(out, "comparison_table.csv"))
  tex_escape <- function(x) {
    x <- gsub("&", "\\&", x, fixed = TRUE)
    x <- gsub("_", "\\_", x, fixed = TRUE)
    x <- gsub("%", "\\%", x, fixed = TRUE)
    x
  }
  tex_rows <- vapply(seq_len(nrow(summary)), function(i) {
    r <- summary[i, , drop = FALSE]
    vals <- vapply(c("ARI_row", "NMI_arithmetic", "ACC"), function(nm) {
      val <- formatted(r[[paste0(nm, "_mean")]], r[[paste0(nm, "_SD")]],
                       if (nm %in% c("used_K", "used_L", "total_sec")) 2L else 4L, TRUE)
      if (val == "--") return(val)
      mark <- if (nm %in% accuracy) paste(c(if (r[[paste0(nm, "_best_B")]]) "B", if (r[[paste0(nm, "_best_P")]]) "P"), collapse = "") else ""
      if (nzchar(mark)) {
        mu <- formatC(r[[paste0(nm, "_mean")]], format = "f", digits = 4L)
        sd <- r[[paste0(nm, "_SD")]]
        val <- paste0("\\mathbf{", mu, "}^{", mark, "}\\;(", if (is.finite(sd)) formatC(sd, format = "f", digits = 4L) else "NA", ")")
      }
      paste0("$", val, "$")
    }, character(1))
    kappas <- vapply(c("kappa_X", "kappa_Z"), function(nm) {
      value <- r[[nm]]
      if (length(value) && is.finite(value)) format(value, trim = TRUE) else "--"
    }, character(1))
    paste0(paste(c(c(bernoulli = "B", poisson = "P")[[r$family]], tex_escape(r$method), kappas, vals,
                  paste0(r$n_success, "/", r$n_requested), paste0(r$n_starts_success, "/", r$n_starts_requested), r$convergence_display), collapse = " & "), " \\\\")
  }, character(1))
  tex <- c("% Requires \\usepackage{graphicx}; no table package is required.",
           "% B/P superscripts identify family-specific best means; all tied eligible means are bold.",
           "\\begin{table}[htbp]", "\\centering", "\\scriptsize",
           "\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{llrrrrrrrr}", "\\hline",
           "Family & Method & $\\kappa_X$ & $\\kappa_Z$ & ARI & NMI & ACC & Retained & Starts & Conv. \\\\", "\\hline",
           tex_rows, "\\hline", "\\end{tabular}%", "}",
           paste0("\\caption{Cora: mean (sample SD) over ", requested, " optimization repetitions, each retaining the best of ", starts_per_rep,
                  " complete starts by the method-specific optimization criterion. B and P denote Bernoulli and Poisson comparisons.}") ,
           "\\label{tab:cora-compare5x5}",
           "\\begin{minipage}{\\textwidth}\\scriptsize",
           paste0("Retained is successful/requested repetitions; Starts is successful/requested complete candidates. Conv. counts converged retained fits; NA means no native convergence flag is available. ",
                  "Finite nonconverged fits and fits with empty blocks remain in the main means. ",
                  "Bold means are maximal among rows with all repetitions and all starts successful within the indicated family; all ties are marked. ",
                  "Incomplete rows are displayed but cannot win. In a family-only report, the comparison is limited to rows present in that report. ",
                  "A winner superscript does not imply statistical significance. Full AA, macro F1, occupancy, tree agreement and timing diagnostics are supplied in the CSV reports."),
           "\\end{minipage}", "\\end{table}")
  writeLines(tex, file.path(out, "comparison_table.tex"), useBytes = TRUE)

  notes <- c(
    paste0("Report scope: ", scope, "; ", requested, " requested optimization repetitions per method/family."),
    paste0("Each repetition requests ", starts_per_rep, " complete candidates and retains one by the method-specific optimization criterion. All metrics belong to the same retained fit; external labels never select starts."),
    "Mean and sample SD describe initialization/optimization variability on one fixed observed dataset; these are not sampling confidence intervals.",
    "Main summaries use successful fits, including finite nonconverged and empty-block fits. No convergence or occupancy filtering is applied.",
    "Missing and failed runs are not imputed. n_success/n_requested counts retained repetitions; n_starts_success/n_starts_requested counts complete candidates. Missing/failed candidate and repetition counts are separate. A repetition with some failed starts can still contribute its retained successful fit, and is marked as having an incomplete start budget.",
    "all_requested_successful, all_requested_starts_successful and all_requested_converged are separate flags. all_successful_criteria_finite is a separate numerical-objective audit, not a stopping rule.",
    "When a method supplies no native convergence flag, convergence_display is NA, n_convergence_unknown counts those fits, and a full-success row has status complete_convergence_not_applicable. Numeric n_converged=0 then does not mean zero fits met a known stopping test.",
    "SD is NA when fewer than two finite successful values are available. A missing method is retained with NA means.",
    "B/P best flags compare the five row-label accuracy means within each family. Only rows with all requested starts and retained repetitions successful and a finite value for every requested repetition are eligible; numerical ties within 1e-12 are all marked.",
    "ARI, arithmetic NMI, ACC, AA and macro F1 evaluate row labels only. No column ground truth is asserted.",
    "Used K/L and row/column tree agreement are diagnostic. Tree agreement measures agreement with the supplied frozen trees, not external accuracy.",
    "Timing means describe successful multi-start repetitions and include all candidates within those repetitions, including failed candidates. *_all_attempts_sum additionally includes costs of repetitions with no successful candidate.",
    "total_sec = initialization_sec + fit_sec includes all complete starts and initialization construction within a repetition. selected_initialization_sec, selected_fit_sec and selected_total_sec describe only its retained candidate. Cached initializations are charged their original construction time to each method.",
    "Data/tree/spectral preprocessing is cached and reported separately. Evaluation, file I/O, package compilation and warm-up are outside fitting times.",
    "Methods have equal complete-candidate budgets, but use their native inputs and stopping rules. Equal restart budgets do not imply identical information access or equal computational work.",
    "selection_value selects starts only within the same method, family and configuration. Its raw values must not rank different model families or methods.",
    "Error bars are mean +/- one sample SD; plots have no figure titles. Hollow points indicate incomplete rows; missing rows retain labels without points.")
  writeLines(notes, file.path(out, "REPORT_NOTES.txt"))
  warn <- if ("warnings" %in% names(all)) !is.na(all$warnings) & nzchar(as.character(all$warnings)) else rep(FALSE, nrow(all))
  candidate_path <- file.path(out, "all_starts.csv")
  if (file.exists(candidate_path)) {
    candidate_rows <- utils::read.csv(candidate_path, stringsAsFactors = FALSE)
    if (all(c("success", "warnings") %in% names(candidate_rows))) {
      warn <- !is.na(candidate_rows$warnings) & nzchar(as.character(candidate_rows$warnings))
      write_csv(candidate_rows[!candidate_rows$success %in% TRUE | warn, , drop = FALSE], file.path(out, "failures_and_warnings.csv"))
    } else write_csv(all[!all$success %in% TRUE | warn, , drop = FALSE], file.path(out, "failures_and_warnings.csv"))
  } else write_csv(all[!all$success %in% TRUE | warn, , drop = FALSE], file.path(out, "failures_and_warnings.csv"))

  if (isTRUE(cfg$make_plots)) for (metric in c("ARI_row", "NMI_arithmetic", "ACC")) {
    draw <- function() {
      old <- graphics::par(mar = c(4.5, 13, 1.2, 1.0)); on.exit(graphics::par(old))
      mu <- summary[[paste0(metric, "_mean")]]; sd <- summary[[paste0(metric, "_SD")]]
      lo <- mu - sd; hi <- mu + sd
      limits <- range(c(0, 1, mu[is.finite(mu)], lo[is.finite(lo)], hi[is.finite(hi)]))
      padding <- 0.03 * diff(limits); limits <- limits + c(-padding, padding)
      y <- rev(seq_len(nrow(summary)))
      labels <- paste0(c(bernoulli = "B", poisson = "P")[summary$family], " | ", summary$method,
                       "  [", summary$n_success, "/", summary$n_requested, "; starts ", summary$n_starts_success, "/", summary$n_starts_requested, "]")
      graphics::plot(NA_real_, NA_real_, xlim = limits, ylim = c(.5, nrow(summary) + .5), yaxt = "n", ylab = "", xlab = paste0(metric, " (mean +/- SD)"), bty = "n")
      graphics::axis(2, at = y, labels = labels, las = 1, tick = FALSE, cex.axis = .78)
      graphics::abline(h = y, col = "#eeeeee")
      colors <- c(bernoulli = "#146C94", poisson = "#B66A22")[summary$family]
      intervals <- is.finite(lo) & is.finite(hi)
      if (any(intervals)) {
        graphics::segments(lo[intervals], y[intervals], hi[intervals], y[intervals], col = colors[intervals], lwd = 1.4)
        graphics::segments(lo[intervals], y[intervals] - .10, lo[intervals], y[intervals] + .10, col = colors[intervals])
        graphics::segments(hi[intervals], y[intervals] - .10, hi[intervals], y[intervals] + .10, col = colors[intervals])
      }
      finite <- is.finite(mu)
      graphics::points(mu[finite], y[finite], col = colors[finite], pch = ifelse(summary$all_requested_successful[finite] & summary$all_requested_starts_successful[finite], 19L, 1L), cex = 1.1)
    }
    stem <- file.path(out, paste0("Cora_", metric, "_mean_SD"))
    height <- max(4.5, 1.5 + .35 * nrow(summary))
    grDevices::pdf(paste0(stem, ".pdf"), width = 10, height = height)
    tryCatch(draw(), finally = grDevices::dev.off())
    grDevices::png(paste0(stem, ".png"), width = 2000, height = round(height * 200), res = 200)
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  print(summary[c("family", "method", "n_success", "n_requested", "n_starts_success", "n_starts_requested", "n_converged", "ARI_row_mean", "NMI_arithmetic_mean", "ACC_mean", "status")], row.names = FALSE)
  invisible(summary)
}
