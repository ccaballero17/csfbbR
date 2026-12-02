# stats_helpers.R
# Paired t-test, one-way repeated measures ANOVA, and two-way repeated-measures
# ANOVA functions.

#---- paired_t_test ------------------------------------------------------------
#' t-test with Cohen's d, mean difference, and 95% CI
#'
#' @param data Long data frame: one row per animal per group, filtered to
#'   what you want to test (e.g. only Type == 'LV').
#' @param y Column with the values to test.
#' @param group Column with the two groups. Default 'Side'.
#' @param id Column identifying each animal. Default 'Animal'.
#' @param paired Paired test?
#'    Default TRUE. FALSE runs Welch's t-test.
#'
#' @return One-row table: mean_diff (group1 - group2), conf.low, conf.high,
#'   statistic (t), df, p, p.signif, d, d_size, p_label, and bracket
#'   positions for bar_plot().
#'
#' @examples
#' paired_t_test(lv_data, 'Average_Area_mm')
#' @export
paired_t_test <- function(data, y, group = "Side", id = "Animal", paired = TRUE) {
  data <- data |>
    ungroup() |>
    arrange(.data[[id]])          # pairs each animal's two values correctly

  form <- reformulate(group, response = y)

  tt <- data |>
    t_test(form, paired = paired, detailed = TRUE) |>
    add_significance() |>
    add_xy_position(x = group)

  d <- data |>
    cohens_d(form, paired = paired) |>
    select(.y., group1, group2, d = effsize, d_size = magnitude)

  tt |>
    left_join(d, by = c(".y.", "group1", "group2")) |>
    rename(mean_diff = estimate) |>
    mutate(p_label = p_format(p, digits = 3, accuracy = 0.0001))
}
#---- paired_qq ----------------------------------------------------------------
#' Q-Q plot of paired differences
#'
#' @param data Long data frame, same as paired_t_test().
#' @param y Column with the values, as text.
#' @param group Column with the two groups. Default 'Side'.
#' @param id Column identifying each animal. Default 'Animal'.
#' @export
paired_qq <- function(data, y, group = "Side", id = "Animal") {
  lv <- if (is.factor(data[[group]])) {
    levels(droplevels(data[[group]]))
  } else {
    sort(unique(data[[group]]))
  }
  if (length(lv) != 2) stop("`", group, "` needs exactly 2 groups; found ",
                            length(lv), ".")

  data |>
    ungroup() |>
    select(all_of(c(id, group, y))) |>
    pivot_wider(names_from = all_of(group), values_from = all_of(y)) |>
    mutate(Diff = .data[[lv[1]]] - .data[[lv[2]]]) |>
    ggqqplot("Diff", title = paste0(y, ": ", lv[1], " \u2212 ", lv[2]))
}
# ---- rm_anova_posthoc() --------------------------------------------------------
#'Repeated-measures ANOVA with Tukey or Dunnett's post-hoc tests and Cohen's d
#'
#'Runs a one-way RM ANOVA (Greenhouse-Geisser corrected)
#'for each measure, followed by Tukey or Dunnett's-adjusted pairwise comparisons
#'and paired Cohen's d. Returns all calculations in one table.
#'
#'@param data WIDE data frame: one row per animal per level of `within`,
#'  with one column per measure (e.g., AUC, Peak).
#'@param measures Column names to analyze, as text, e.g. c('AUC', 'Peak').
#'  Leave as NULL to analyze every numeric column.
#'@param id Column identifying each animal. Default 'Animal'.
#'@param within The repeated factor. Default 'Region'.
#'@param es ANOVA effect size: 'ges' (generalized eta squared, default)
#'  or 'pes' (partial eta squared).
#'@param posthoc Choice between Tukey's or Dunnett's post-hoc analysis.
#'@param ref Identifies the reference for Dunnett's post-hoc analysis.
#'@param emmeans_model 'univariate' (pooled error, default) or
#'  'multivariate' (separate error per contrast).
#'@param cutpoints Edges of significance intervals for Tukey p-values.
#'  Default c(0, 0.001, 0.01, 0.05, 0.08, 1).
#'@param symbols Labels for each significance interval.
#'  Default c("***", "**", "*", "nearing", "ns").
#'
#'@return A table with one row per post-hoc comparison per measure:
#'    ANOVA results (columns starting 'ANOVA_') GG_Eps, post-hoc results
#'    (columns starting 'Posthoc_'), Posthoc_d (Cohen's d), Posthoc_d_size, and
#'    Posthoc_Sig.
#'
#'@examples
#'rm_anova_posthoc(A594_metrics)
#'rm_anova_posthoc(A594_metrics, measures = c('AUC', 'Peak'))
#'rm_anova_posthoc(A594_metrics, posthoc = "dunnett",
#'  ref = "CC", emmeans_model = "univariate")
#'@export
rm_anova_posthoc <- function(data,
                           measures      = NULL,
                           id            = "Animal",
                           within        = "Region",
                           es            = "ges",
                           posthoc       = c("tukey", "dunnett"),
                           ref           = NULL,
                           emmeans_model = c("univariate", "multivariate"),
                           cutpoints     = c(0, 0.001, 0.01, 0.05, 0.08, 1),
                           symbols       = c("***", "**", "*", "nearing", "ns")) {

  posthoc       <- match.arg(posthoc)
  emmeans_model <- match.arg(emmeans_model)
  if (posthoc == "dunnett" && is.null(ref)) {
    stop("Dunnett needs a reference level, e.g. ref = 'CC'.")
  }

  # Default: every numeric column except the id and within columns
  if (is.null(measures)) {
    measures <- data |>
      select(where(is.numeric)) |>
      names() |>
      setdiff(c(id, within))
  }

  data |>
    ungroup() |>
    pivot_longer(cols = all_of(measures),
                 names_to = "Measure", values_to = "Value") |>
    group_by(Measure) |>
    nest() |>
    mutate(
      Test   = map(data, \(d) aov_ez(id = id, dv = "Value",
                                     data = d, within = within,
                                     include_aov = emmeans_model == "univariate")),
      ANOVA  = map(Test, \(f) as.data.frame(nice(f, es = es))),
      # GG epsilon only exists with 3+ levels; NA otherwise
      GG_Eps = map_dbl(Test, \(f) tryCatch(
        summary(f)$pval.adjustments[1, "GG eps"],
        error = \(e) NA_real_)),
      Posthoc  = map2(Test, data, \(f, d) {
        em <- emmeans(f, specs = within, model = emmeans_model)

        ph <- if (posthoc == "dunnett") {
          ref_i <- match(ref, levels(factor(d[[within]])))
          if (is.na(ref_i)) stop("ref = '", ref, "' isn't a level of ", within, ".")
          contrast(em, method = "trt.vs.ctrl", ref = ref_i, adjust = "dunnettx")
        } else {
          pairs(em, adjust = "tukey")
        }

        ph <- as_tibble(summary(ph, infer = TRUE)) |>
          mutate(contrast = str_remove_all(as.character(contrast), "[()]"),
                 Method   = posthoc,
                 Model    = emmeans_model)

        # Cohen's d in both directions, so Dunnett's "CP - CC" labels match
        eff <- d |>
          arrange(.data[[id]]) |>
          cohens_d(reformulate(within, response = "Value"), paired = TRUE)
        eff <- bind_rows(
          transmute(eff, contrast = paste(group1, "-", group2),
                    d = effsize,  d_size = magnitude),
          transmute(eff, contrast = paste(group2, "-", group1),
                    d = -effsize, d_size = magnitude)
        )

        left_join(ph, eff, by = "contrast")
      })
    ) |>
    select(Measure, ANOVA, GG_Eps, Posthoc) |>
    unnest(ANOVA, names_sep = "_") |>
    unnest(Posthoc, names_sep = "_") |>
    add_significance(p.col = "Posthoc_p.value", output.col = "Posthoc_Sig",
                     cutpoints = cutpoints, symbols = symbols) |>
    ungroup()
}




# ---- rm_qq -------------------------------------------------------------------
#' Q-Q plots of RM ANOVA residuals for each measure
#'
#' @param data Wide data frame, same as rm_anova_tukey().
#' @param measures Columns to check. NULL checks every numeric column.
#' @param id Column identifying each animal. Default 'Animal'.
#' @param within The repeated factor. Default 'Region'.
#' @export
rm_qq <- function(data, measures = NULL, id = "Animal", within = "Region") {
  if (is.null(measures)) {
    measures <- data |>
      select(where(is.numeric)) |>
      names() |>
      setdiff(c(id, within))
  }

  data |>
    ungroup() |>
    pivot_longer(cols = all_of(measures),
                 names_to = "Measure", values_to = "Value") |>
    group_by(Measure) |>
    nest() |>
    mutate(resid = map(data, \(d) {
      fit <- aov_ez(id = id, dv = "Value", data = d, within = within)
      tibble(resid = residuals(fit))
    })) |>
    select(Measure, resid) |>
    unnest(resid) |>
    ggplot(aes(sample = resid)) +
    stat_qq() +
    stat_qq_line() +
    facet_wrap(~ Measure, scales = "free") +
    labs(x = "Theoretical quantiles", y = "Residuals") +
    theme_claire()
}

# ---- posthoc_brackets() --------------------------------------------------------
#' Converts a post-hoc table into bracket positions for bar plots.
#'
#' @param posthoc_tbl Post-hoc contrasts table
#'  (needs `Posthoc_contrast` and `Posthoc_p.value` columns)
#' @param data The data frame that was plotted.
#' @param y Column name of the plotted value, as a string.
#' @param x Column on the x-axis, as a string.
#'  Default is `Region`.
#' @param measure_col Name of column holding measurement names.
#'  Default `Measure` only examines Measure column.
#' @param comparisons List of post-hoc comparisons to keep, e.g.
#'  list(c('CC', 'SpN'), c('CC', 'CP'))
#'  Default NULL keeps all comparisons.
#' @param p_max Keeps all post-hoc comparisons less than the given value.
#'  Default NULL keeps all comparisons.
#' @param y_start Determines where the brackets should go.
#' @param step Space between stacked brackets, as a fraction of the data range.
#' @export
posthoc_brackets <- function(posthoc_tbl,
                           data,
                           y,
                           x = 'Region',
                           measure_col = 'Measure',
                           comparisons = NULL,
                           p_max = NULL,
                           y_start = NULL,
                           step = 0.12) {

  #Keep only the measurement being plotted.
  if (!is.null(measure_col)) {
    posthoc_tbl <- posthoc_tbl[posthoc_tbl[[measure_col]] == y, ]
  }

  #Axis info for bracket heights.
  y_top <- if (is.null(y_start)) max(data[[y]], na.rm = TRUE) else y_start
  y_range <- diff(range(data[[y]], na.rm = TRUE))

  #Split contrasts and make labels.
  out <- posthoc_tbl |>
    as_tibble() |>
    separate_wider_delim(Posthoc_contrast, delim = ' - ',
                        names = c('group1', 'group2')) |>
    mutate(
      across(c(group1, group2), \(g) str_remove_all(str_trim(g), "^\\(|\\)$")),
      p_label = if (is.numeric(`Posthoc_p.value`)) {
        ifelse(`Posthoc_p.value` < 0.001, "<0.001", sprintf("%.3f", `Posthoc_p.value`))
      } else {
        `Posthoc_p.value`
      })

  #Pick comparisons.
  if (!is.null(comparisons)) {
    key    <- mapply(\(a, b) paste(sort(c(a, b)), collapse = " | "),
                     out$group1, out$group2)
    wanted <- vapply(comparisons, \(x) paste(sort(x), collapse = " | "), character(1))
    out    <- out[key %in% wanted, ]
  }

  #Significance filter.
  if (!is.null(p_max)) {
    out <- out[out$`Posthoc_p.value` < p_max, ]
  }

  if (nrow(out) == 0) {
    warning("No comparisons left to plot; use test = NULL instead.")
  }

  # Narrow brackets low, wide brackets on top.
  lvls <- levels(factor(data[[x]]))
  out <- out |>
    mutate(pos1 = match(group1, lvls),
           pos2 = match(group2, lvls),
           span = abs(pos2 - pos1),
           left = pmin(pos1, pos2)) |>
    arrange(span, left) |>
    select(-pos1, -pos2, -span, -left)

  #Bracket heights.
  out |>
    mutate(y.position = y_top + y_range * step * row_number())

}

# ---- rm_anova2() -------------------------------------------------------------
#' Two-way repeated-measures ANOVA with simple-effects post hoc tests
#'
#' Runs a two-way RM ANOVA (Greenhouse-Geisser corrected) for each measure,
#' then compares the levels of each factor within each level of the other,
#' with mean differences, 95% CIs, and paired Cohen's d.
#'
#' @param data Data frame with one row per animal per combination of the two
#'   `within` factors, and one column per measure (e.g., AUC, Peak).
#' @param measures Columns to analyze, as text. NULL analyzes every numeric column.
#' @param id Column identifying each animal. Default 'Animal'.
#' @param within The two repeated factors. Default c('Region', 'Distance').
#' @param es ANOVA effect size: 'ges' (default) or 'pes'.
#' @param posthoc List of available post-hoc analyses. Includes "dunnett"
#'    (default), "tukey", or "consec" (adjacent levels, Holms-adjusted),
#'    e.g. list(Region = 'dunnett', Distance = 'consec')
#' @param ref List giving the Dunnett reference level for the factors that use it.
#' @param emmeans_model "univariate" (pooled error, default) or
#'    "multivariate" (separate error per contrast)
#' @param adjust_2 Correction for factors with only 2 levels (one comparison
#'   per level of the other factor), applied across those comparisons.
#'   Default 'holm'.
#' @param cutpoints,symbols Significance intervals and labels, as in
#'   rm_anova_posthoc().
#' @return A list: `anova` (one row per effect per measure, with GG_Eps) and
#'   `posthoc` (one row per comparison per measure).
#' @examples
#' rm_anova2(A594_metrics,
#'           posthoc = list(Region = 'dunnett', Distance = 'consec'),
#'           ref    = list(Region = 'CC'))
#' @export
rm_anova2 <- function(data,
                      measures      = NULL,
                      id            = "Animal",
                      within        = c("Region", "Distance"),
                      es            = "ges",
                      posthoc       = list(),
                      ref           = list(),
                      emmeans_model = c("univariate", "multivariate"),
                      adjust_2      = "holm",
                      cutpoints     = c(0, 0.001, 0.01, 0.05, 0.08, 1),
                      symbols       = c("***", "**", "*", "nearing", "ns")) {

  if (length(within) != 2) stop("`within` needs exactly two factors.")

  emmeans_model <- match.arg(emmeans_model)

  if (is.null(measures)) {
    measures <- data |>
      select(where(is.numeric)) |>
      names() |>
      setdiff(c(id, within))
  }

  # Compare the levels of `spec` within each level of `by`
  simple_effects <- function(fit, d, spec, by) {
    n_lv   <- n_distinct(d[[spec]])
    method <- if (is.null(posthoc[[spec]])) "tukey" else posthoc[[spec]]
    em     <- emmeans(fit, specs = spec, by = by, model = emmeans_model)

    if (n_lv == 2) {
      res <- summary(pairs(em), by = NULL, adjust = adjust_2, infer = TRUE)
      adj <- adjust_2
    } else if (method == "dunnett") {
      ref_i <- match(ref[[spec]], levels(factor(d[[spec]])))
      if (is.na(ref_i)) stop("Dunnett needs ref = list(", spec, " = '...').")
      res <- summary(contrast(em, method = "trt.vs.ctrl", ref = ref_i),
                     adjust = "dunnettx", infer = TRUE)
      adj <- "dunnett"
    } else if (method == "consec") {
      res <- summary(contrast(em, method = "consec"),
                     adjust = "holm", infer = TRUE)
      adj <- "consec (holm)"
    } else {
      res <- summary(pairs(em), adjust = "tukey", infer = TRUE)
      adj <- "tukey"
    }

    res <- as_tibble(res) |>
      rename(At = all_of(by)) |>
      mutate(Compare  = spec,
             Within   = by,
             At       = as.character(At),
             contrast = gsub("[()]", "", contrast),
             Adjust   = adj,
             Model    = emmeans_model)

    # Cohen's d in both directions (Dunnett and consec flip the order)
    eff <- d |>
      group_by(across(all_of(by))) |>
      arrange(.data[[id]], .by_group = TRUE) |>
      cohens_d(reformulate(spec, response = "Value"), paired = TRUE) |>
      ungroup()
    eff <- bind_rows(
      transmute(eff, At = as.character(.data[[by]]),
                contrast = paste(group1, "-", group2),
                d = effsize,  d_size = magnitude),
      transmute(eff, At = as.character(.data[[by]]),
                contrast = paste(group2, "-", group1),
                d = -effsize, d_size = magnitude)
    )

    left_join(res, eff, by = c("At", "contrast"))
  }
  # Fit one model per measure
  fits <- data |>
    ungroup() |>
    pivot_longer(cols = all_of(measures),
                 names_to = "Measure", values_to = "Value") |>
    group_by(Measure) |>
    nest() |>
    mutate(Test = map(data, \(d) aov_ez(id = id, dv = "Value",
                                        data = d, within = within,
                                        include_aov = emmeans_model == "univariate")))

  # ANOVA table, with GG epsilon for each effect that has one
  anova_tbl <- fits |>
    mutate(ANOVA = map(Test, \(f) {
      tbl <- as.data.frame(nice(f, es = es)) |>
        mutate(Effect = str_trim(Effect))
      gg <- tryCatch({
        adj <- summary(f)$pval.adjustments
        tibble(Effect = rownames(adj), GG_Eps = adj[, "GG eps"])
      }, error = \(e) tibble(Effect = character(), GG_Eps = numeric()))
      left_join(tbl, gg, by = "Effect")
    })) |>
    select(Measure, ANOVA) |>
    unnest(ANOVA) |>
    ungroup()

  # Simple effects in both directions
  posthoc_tbl <- fits |>
    mutate(Post = map2(Test, data, \(f, d) bind_rows(
      simple_effects(f, d, spec = within[2], by = within[1]),
      simple_effects(f, d, spec = within[1], by = within[2])
    ))) |>
    select(Measure, Post) |>
    unnest(Post) |>
    ungroup() |>
    add_significance(p.col = "p.value", output.col = "Sig",
                     cutpoints = cutpoints, symbols = symbols) |>
    relocate(Measure, Compare, Within, At, contrast)

  list(anova = anova_tbl, posthoc = posthoc_tbl)
}

# ---- anova2_brackets() -------------------------------------------------------
#' Bracket positions for grouped bar plots from rm_anova2() post hoc results
#'
#' @param posthoc_tbl The `posthoc` table from rm_anova2().
#' @param data The data frame that was plotted.
#' @param y Column name of the plotted value, as text.
#' @param x Factor on the x-axis. Default 'Distance'.
#' @param fill Factor shown as side-by-side bars. Default 'Region'.
#' @param measure_col Column holding measure names. Default 'Measure'.
#' @param compare Which comparisons to show: 'Region', 'Distance', or both.
#'   Default NULL shows both.
#' @param comparisons List of pairs to keep, e.g. list(c('CC', 'CP')) or
#'   list(c('0-25', '25-50')). Default NULL keeps all.
#' @param p_max Keep comparisons with p below this value. Default NULL keeps all.
#' @param y_start Height of the lowest bracket. Default: just above the highest point.
#' @param step Space between bracket rows, as a fraction of the data range.
#' @param bar_width Width of each bar; must match grouped_bar_plot(). Default 0.4.
#' @export
anova2_brackets <- function(posthoc_tbl, data, y,
                             x           = "Distance",
                             fill        = "Region",
                             measure_col = "Measure",
                             compare     = NULL,
                             comparisons = NULL,
                             p_max       = NULL,
                             y_start     = NULL,
                             step        = 0.08,
                             bar_width   = 0.4) {

  # 1. Keep the measure and comparison type wanted
  tbl <- posthoc_tbl
  if (!is.null(measure_col)) tbl <- tbl[tbl[[measure_col]] == y, ]
  if (!is.null(compare))     tbl <- tbl[tbl$Compare %in% compare, ]

  # 2. Bar positions: bins at 1, 2, 3...; sides offset left/right of each bin
  x_lv <- levels(factor(data[[x]]))
  f_lv <- levels(factor(data[[fill]]))
  off  <- (seq_along(f_lv) - (length(f_lv) + 1) / 2) * bar_width

  y_top   <- if (is.null(y_start)) max(data[[y]], na.rm = TRUE) else y_start
  y_range <- diff(range(data[[y]], na.rm = TRUE))

  # 3. Split contrasts and turn them into x positions
  out <- tbl |>
    separate_wider_delim(contrast, delim = " - ",
                         names = c("group1", "group2")) |>
    mutate(
      across(c(group1, group2), str_trim),
      p_label = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)),
      x1 = ifelse(Compare == fill,
                  match(At, x_lv) + off[match(group1, f_lv)],
                  match(group1, x_lv) + off[match(At, f_lv)]),
      x2 = ifelse(Compare == fill,
                  match(At, x_lv) + off[match(group2, f_lv)],
                  match(group2, x_lv) + off[match(At, f_lv)]),
      xmin = pmin(x1, x2),
      xmax = pmax(x1, x2)
    ) |>
    select(-x1, -x2)

  if (anyNA(out$xmin)) {
    warning("Some comparisons didn't match the plot's levels; check spelling of ",
            x, " and ", fill, " levels.")
    out <- out[!is.na(out$xmin), ]
  }

  # 4. Pick comparisons
  if (!is.null(comparisons)) {
    key    <- mapply(\(a, b) paste(sort(c(a, b)), collapse = " | "),
                     out$group1, out$group2)
    wanted <- vapply(comparisons, \(x) paste(sort(x), collapse = " | "), character(1))
    out    <- out[key %in% wanted, ]
  }

  # 5. Significance filter
  if (!is.null(p_max)) out <- out[out$p.value < p_max, ]

  if (nrow(out) == 0) {
    warning("No comparisons left to plot; use test = NULL instead.")
    return(out)
  }

  # 6. Stack: narrow first, each on the lowest row where it doesn't overlap
  out   <- out[order(out$xmax - out$xmin, out$xmin), ]
  level <- integer(nrow(out))
  for (i in seq_len(nrow(out))) {
    lv <- 1
    prev <- seq_len(i - 1)
    while (any(level[prev] == lv &
               out$xmin[prev] < out$xmax[i] + 0.05 &
               out$xmax[prev] > out$xmin[i] - 0.05)) {
      lv <- lv + 1
    }
    level[i] <- lv
  }

  out |>
    mutate(y.position = y_top + y_range * step * level)
}

# ---- geo_summary --------------------------------------------------------------
#' Geometric mean and 95% CI by group
#'
#' Log10-transforms a positive column, averages within each group, and
#' back-transforms the mean and its t-based confidence interval.
#'
#' @param data Data frame with one row per animal per group.
#' @param y Column with the raw (untransformed, positive) values, as text.
#' @param group Grouping column. Default 'Region'.
#' @param conf Confidence level. Default 0.95.
#' @return One row per group: n, Gmean, Lower, Upper.
#' @examples
#' geo_summary(A594_metrics, 'MeanInt_Tissue_Frac')
#' @export
geo_summary <- function(data, y, group = "Region", conf = 0.95) {
  if (any(data[[y]] <= 0, na.rm = TRUE)) {
    stop("`", y, "` has zero or negative values;
         geometric means need positive values.")
  }

  data |>
    ungroup() |>
    group_by(.data[[group]]) |>
    summarise(
      n     = sum(!is.na(.data[[y]])),
      m     = mean(log10(.data[[y]]), na.rm = TRUE),
      sem    = sd(log10(.data[[y]]), na.rm = TRUE) / sqrt(n),
      tcrit = qt(1 - (1 - conf) / 2, n - 1),
      Gmean = 10^m,
      Lower = 10^(m - tcrit * sem),
      Upper = 10^(m + tcrit * sem),
      .groups = "drop"
    ) |>
    select(-m, -sem, -tcrit)
}

# ---- add_fold() --------------------------------------------------------------
#' Back-transform log10 post-hoc estimates to fold-changes
#'
#' Use only for measures analyzed on the log10 scale.
#'
#' @param stats_tbl Output of rm_anova_posthoc(),
#'    usually filtered to one Measure.
#' @return The table with Fold, Fold_Lower, and Fold_Upper added.
#' @examples
#' A594_stats |>
#'   dplyr::filter(Measure == 'logMeanInt_Tissue_Frac') |>
#'   add_fold()
#' @export
add_fold <- function(stats_tbl) {
  stats_tbl |>
    mutate(Fold       = 10^.data$Posthoc_estimate,
           Fold_Lower = 10^.data$Posthoc_lower.CL,
           Fold_Upper = 10^.data$Posthoc_upper.CL)
}
