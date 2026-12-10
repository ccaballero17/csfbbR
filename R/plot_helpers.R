# plot_helpers.R

# ---- Okabe-Ito colorblind-safe palette --------------------------------------
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")

# ---- Fixed colors for known groups ------------------------------------------
# Any group listed here always gets this color. Groups not listed get the
# next unused Okabe-Ito color automatically. Add new entries as needed.
group_colors <- c(CC = "#CC79A7", CP = "#56B4E9", SpN = "#009E73")

#'' Pick colors for groups
#' Builds a named color vector for the groups present in the data:
#' fixed colors for known groups, unused Okabe-Ito colors for the rest.
#' @export
pick_colors <- function(groups, fixed = group_colors, backup = okabe_ito) {
  groups  <- sort(unique(as.character(groups)))
  out     <- fixed[intersect(groups, names(fixed))]
  others  <- setdiff(groups, names(fixed))
  spare   <- setdiff(backup, out)
  if (length(others) > 0) out[others] <- spare[seq_along(others)]
  out
}

# ---- bar_plot() ------------------------------------------------------
#'Creation of paired bar-plot
#'
#'Creates a paired bar plot in which mean + SEM is plotted in bars,
#'and individual values plus connecting lines are added on top.
#'
#'@param data Ungrouped data frame: one row per animal per level of `within`,
#'  with one column per measure (e.g., AUC, Peak).
#'@param x,y,id Column names
#'@param y_label y-axis title
#'@param x_labels x-axis labels
#'@param test Output of statistical test (optional; adds the p-value bracket)
#'@param point_size Size of data points
#'@param label_size Size of p-value labels
#'@param bracket_size Width of comparison bracket lines
#'@param tip_length Length of comparison brackets
#'@param y_max,y_by Top of the y-axis and tick spacing (optional)
#'@param nudge How far to raise the p-value bracket, in y-axis units
#'@param lines Add lines that connect paired data points. Default FALSE.
#'@param top_space Add space on top of the graph for brackets.
#'
#'@return A formatted paired bar plot.
#'
#'@examples
#'bar_plot(LV_area)
#'bar_plot(LV_area, y_label = 'Distance (µm)', nudge = 0.2)
#'@export
bar_plot <- function(data, y, y_label,
                            x            = "Side",
                            id           = "Animal",
                            test         = NULL,
                            point_size   = 2.5,
                            label_size   = 3.88,
                            bracket_size = 0.3,
                            tip_length   = 0.05,
                            y_max        = NULL,
                            y_by         = NULL,
                            nudge        = 0,
                            x_labels     = waiver(),
                            colors       = c("#CC79A7", "#56B4E9"),
                            lines        = FALSE,
                            family       = "Arial",
                            top_space    = 0) {

  p <- ggplot(data, aes(x = .data[[x]], y = .data[[y]])) +
    stat_summary(aes(fill = .data[[x]]), fun = mean, geom = "col",
                 color = "black", width = 0.6) +
    stat_summary(fun = mean,
                 fun.min = mean,
                 fun.max = \(v) mean(v) + sd(v) / sqrt(length(v)),
                 geom = "errorbar", width = 0.2) +
    (if (lines) geom_line(aes(group = .data[[id]]), color = "grey40")
     else NULL) +
    geom_point(size = point_size,
               position = if (lines) 'identity'
               else position_jitter(width = 0.08,
                                    height = 0,
                                    seed = 1)) +
    scale_fill_manual(values = colors) +
    scale_x_discrete(labels = x_labels) +
    labs(x = NULL, y = y_label) +
    guides(y = guide_axis(cap = "upper")) +
    theme_claire(base_family = family) +
    theme(plot.margin = margin(t = top_space, r = 5, b = 5, l = 5))

  if (!is.null(y_max) && !is.null(y_by)) {
    p <- p +
      scale_y_continuous(breaks = seq(0, y_max, y_by),
                         expand = expansion(mult = c(0, 0.05))) +
      coord_cartesian(ylim = c(0, y_max), clip = "off")
  } else {
    p <- p + scale_y_continuous(expand = expansion(mult = c(0, 0.05)))
  }

  if (!is.null(test)) {
    p <- p + stat_pvalue_manual(test, label = "p = {p_label}",
                                tip.length = tip_length,
                                bracket.size = bracket_size,
                                bracket.nudge.y = nudge,
                                family = family,
                                size = label_size,
                                label.size = label_size)
  }

  p
}

# ---- plot_profile_line() -------------------
#'Creation of plot profile
#'
#'Creates a plot profile with a SEM ribbon.
#'
#'@param data Output of plot profile summary,
#'  or any data with x, Mean, SEM, group
#'@param x_label,y_label Axis titles
#'@param colors Leave as NULL to use group_colors (with Okabe-Ito backups
#'  for any group not listed there), or pass your own vector for one graph
#'@param x_max,x_by,y_max,y_by Axis limits and tick spacing (optional)
#'@param legend Legend position ("right", "top", "bottom", "none",
#'  or c(0.8, 0.8) for inside the plot, as fractions of the panel)
#'
#'@return A formatted plot profile.
#'
#'@examples
#'plot_profile(A594_data)
#'plot_profile(A594_data, )
#'@export
plot_profile_line <- function(data,
                         x        = "Distance",
                         mean     = "Mean",
                         se       = "SEM",
                         group    = "Region",
                         x_label  = "Distance (µm)",
                         y_label  = "Intensity (AU)",
                         colors   = NULL,
                         x_max    = NULL, x_by = NULL,
                         y_max    = NULL, y_by = NULL,
                         y_min    = 0,
                         ribbon_alpha = 0.25,
                         line_width   = 0.8,
                         legend   = "right",
                         family   = "Arial") {

  if (is.null(colors)) colors <- pick_colors(data[[group]])

  p <- ggplot(data, aes(x = .data[[x]], y = .data[[mean]],
                        color = .data[[group]], fill = .data[[group]])) +
    geom_ribbon(aes(ymin = .data[[mean]] - .data[[se]],
                    ymax = .data[[mean]] + .data[[se]]),
                alpha = ribbon_alpha, color = NA) +
    geom_line(linewidth = line_width) +
    scale_color_manual(values = colors) +
    scale_fill_manual(values = colors) +
    labs(x = x_label, y = y_label, color = NULL, fill = NULL) +
    theme_claire(base_family = family) +
    theme(legend.position = legend)

  if (!is.null(x_max) && !is.null(x_by)) {
    p <- p + scale_x_continuous(limits = c(0, x_max),
                                breaks = seq(0, x_max, x_by),
                                expand = expansion(mult = c(0, 0.02)))
  } else {
    p <- p + scale_x_continuous(expand = expansion(mult = c(0, 0.02)))
  }

  if (!is.null(y_max) && !is.null(y_by)) {
    p <- p + scale_y_continuous(limits = c(y_min, y_max),
                                breaks = seq(y_min, y_max, y_by),
                                expand = expansion(mult = c(0, 0.05)))
  } else {
    p <- p + scale_y_continuous(expand = expansion(mult = c(0, 0.05)))
  }

  p
}

# ---- grouped_bar_plot() ------------------------------------------------------
#' Grouped bar plot for two within-subject factors
#'
#' @param data Long data frame with one row per animal per x/fill combination.
#' @param y Column name of the plotted value, as text.
#' @param y_label Y-axis title.
#' @param x Factor on the x-axis. Default 'Distance'.
#' @param fill Factor shown as side-by-side bars. Default 'Side'.
#' @param id Column identifying each animal. Default 'Animal'.
#' @param test Output of posthoc_brackets() (optional).
#' @param lines Connect each animal's two bars within a bin? Default FALSE.
#' @param bar_width Width of each bar; must match posthoc_brackets(). Default 0.4.
#' @export
grouped_bar_plot <- function(data, y, y_label,
                             x             = "Distance",
                             fill          = "Side",
                             id            = "Animal",
                             test          = NULL,
                             lines         = FALSE,
                             colors        = c("#E69F00", "#56B4E9"),
                             bar_width     = 0.4,
                             x_label       = NULL,
                             y_max         = NULL,
                             y_by          = NULL,
                             top_space     = 0,
                             tip_length    = 0.01,
                             bracket_width = 0.3,
                             bracket_color = "black",
                             label_size    = 14,
                             family        = "Arial") {

  x_lv <- levels(factor(data[[x]]))
  f_lv <- levels(factor(data[[fill]]))
  off  <- (seq_along(f_lv) - (length(f_lv) + 1) / 2) * bar_width

  d <- data |>
    ungroup() |>
    mutate(.fill = factor(.data[[fill]], levels = f_lv),
           .x    = match(as.character(.data[[x]]), x_lv) +
             off[match(as.character(.data[[fill]]), f_lv)])

  summ <- d |>
    group_by(.x, .fill) |>
    summarise(mean = mean(.data[[y]], na.rm = TRUE),
              sem  = sd(.data[[y]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[y]]))),
              .groups = "drop")

  p <- ggplot() +
    geom_col(data = summ, aes(x = .x, y = mean, fill = .fill),
             width = bar_width, color = "black") +
    geom_errorbar(data = summ, aes(x = .x, ymin = mean, ymax = mean + sem),
                  width = bar_width / 3) +
    (if (lines) geom_line(data = d,
                          aes(x = .x, y = .data[[y]],
                              group = interaction(.data[[id]], .data[[x]])),
                          color = "grey40") else NULL) +
    geom_point(data = d, aes(x = .x, y = .data[[y]]), size = 2.5,
               position = if (lines) "identity" else
                 position_jitter(width = bar_width / 6, height = 0, seed = 1)) +
    scale_fill_manual(values = colors, name = NULL) +
    scale_x_continuous(breaks = seq_along(x_lv), labels = x_lv) +
    labs(x = x_label, y = y_label) +
    guides(y = guide_axis(cap = "upper")) +
    theme_claire(base_family = family) +
    theme(plot.margin = margin(t = top_space, r = 5, b = 5, l = 5))

  if (!is.null(y_max) && !is.null(y_by)) {
    p <- p +
      scale_y_continuous(breaks = seq(0, y_max, y_by),
                         expand = expansion(mult = c(0, 0.05))) +
      coord_cartesian(ylim = c(0, y_max), clip = "off")
  } else {
    p <- p + scale_y_continuous(expand = expansion(mult = c(0, 0.05)))
  }

  if (!is.null(test) && nrow(test) > 0) {
    p <- p + stat_pvalue_manual(test, label = "p = {p_label}",
                                xmin = "xmin", xmax = "xmax",
                                tip.length = tip_length,
                                bracket.size = bracket_width,
                                color = bracket_color,
                                family = family,
                                label.size = label_size / .pt)
  }

  p
}

# ---- geo_plot() --------------------------------------------------------------
#' Individual values with geometric mean and 95% CI on a log axis
#'
#' @param data Data frame, one row per animal per group, with RAW values.
#' @param y Column to plot (raw, positive values), as text.
#' @param x Grouping column on the x-axis. Default 'Region'.
#' @param y_label Y-axis title. Default is the column name.
#' @param brackets Optional bracket table from posthoc_brackets().
#' @param bracket_y Optional bracket heights in raw units, lowest first,
#'   e.g. c(3.4, 3.9). Overrides the heights in `brackets`.
#' @param breaks,limits Y-axis breaks and limits, in raw units.
#' @param ref_line Height of the dashed reference line. NULL for none. Default 1.
#' @param lines Connect each animal's values? Default FALSE.
#' @param id Animal column, used when lines = TRUE. Default 'Animal'.
#' @param colors Named vector of colors. Default uses pick_colors().
#' @param tip_length Length of bracket tips. Default 0.05.
#' @examples
#' geo_plot(A594_metrics, 'MeanInt_Tissue_Frac',
#'          y_label = 'Tissue/Barrier Intensity Ratio',
#'          breaks = c(0.5, 0.75, 1, 1.5, 2, 3), limits = c(0.45, 4))
#' @export
geo_plot <- function(data, y, x = "Region", y_label = y,
                     brackets = NULL, bracket_y = NULL,
                     breaks = waiver(), limits = NULL,
                     ref_line = 1, lines = FALSE, id = "Animal",
                     colors = NULL, tip_length = 0.05) {

  gm <- geo_summary(data, y, group = x)
  if (is.null(colors)) colors <- pick_colors(data[[x]])

  p <- ggplot(data, aes(x = .data[[x]], y = .data[[y]]))

  if (!is.null(ref_line)) {
    p <- p + geom_hline(yintercept = ref_line, linetype = "dashed",
                        colour = "grey60")
  }
  if (lines) {
    p <- p + geom_line(aes(group = .data[[id]]), colour = "grey85")
  }

  p <- p +
    geom_point(aes(colour = .data[[x]]), size = 2) +
    geom_errorbar(data = gm,
                  aes(x = .data[[x]], ymin = .data$Lower, ymax = .data$Upper),
                  inherit.aes = FALSE, width = 0.15, linewidth = 0.7) +
    geom_point(data = gm, aes(x = .data[[x]], y = .data$Gmean),
               inherit.aes = FALSE, shape = 95, size = 12)

  if (!is.null(brackets) && nrow(brackets) > 0) {
    if (!is.null(bracket_y)) {
      brackets$y.position <- bracket_y[seq_len(nrow(brackets))]
    }
    p <- p + stat_pvalue_manual(brackets, label = "p_label",
                                tip.length = tip_length)
  }

  p +
    scale_colour_manual(values = colors) +
    scale_y_log10(breaks = breaks, limits = limits) +
    guides(y = guide_axis(cap = "upper")) +
    labs(x = NULL, y = y_label) +
    theme_claire() +
    theme(legend.position = "none")
}
