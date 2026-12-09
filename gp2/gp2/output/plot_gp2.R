# Typeset the control name with a true subscript in plot labels.
chemical_labels <- function(values) {
  control <- paste0("ddH", "\u2082", "O")
  as.expression(lapply(as.character(values), function(value) {
    position <- regexpr(control, value, fixed = TRUE)[1L]
    if (is.na(position) || position < 0L) return(value)
    before <- substr(value, 1L, position - 1L)
    after <- substring(value, position + nchar(control))
    bquote(.(before) * plain(ddH)[2] * plain(O) * .(after))
  }))
}

# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Stage 3: publication-style treatment curves using ggplot2 and ggpubr.
# From the project root:
# Rscript "output test 2/plot_gp2.R" [ros_summary.csv] [output-directory]
# Add --check-input to validate inputs without requiring plotting packages.
# API references: https://ggplot2.tidyverse.org/reference/ggsave.html
# https://rpkgs.datanovia.com/ggpubr/reference/theme_pubr.html

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check-input" %in% args
args <- args[args != "--check-input"]
input <- if (length(args)) args[1L] else "output test 2/ros_summary.csv"
output <- if (length(args) >= 2L) args[2L] else dirname(input)
if (!file.exists(input)) stop("Summary input does not exist: ", input)
local_library <- file.path(dirname(input), ".r-library")
if (dir.exists(local_library)) .libPaths(c(normalizePath(local_library, winslash = "/"), .libPaths()))

plot_data <- utils::read.csv(input, stringsAsFactors = FALSE, check.names = FALSE,
                             na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8")
required <- c("plate_id", "condition", "time_min", "n", "mean_RLU", "sd_RLU", "se_RLU", "replicate_unit")
if (!nrow(plot_data) || !all(required %in% names(plot_data))) stop("Invalid summary schema.")
if (length(unique(plot_data$plate_id)) != 1L) stop("Separate plates require an explicit plotting design.")
if (anyDuplicated(plot_data[c("condition", "time_min")])) stop("Duplicate condition/time summaries.")
for (field in c("time_min", "n", "mean_RLU", "sd_RLU", "se_RLU")) {
  if (!is.numeric(plot_data[[field]]) || any(is.infinite(plot_data[[field]]))) {
    stop("Invalid numeric summary column: ", field)
  }
}
if (anyNA(plot_data$time_min) || anyNA(plot_data$n) || any(plot_data$n < 0) ||
    any(plot_data$n != floor(plot_data$n)) || anyNA(plot_data$replicate_unit) ||
    any(plot_data$replicate_unit != "well")) stop("Invalid time, counts, or replicate unit.")
if (any(plot_data$se_RLU < 0, na.rm = TRUE) || any(plot_data$sd_RLU < 0, na.rm = TRUE)) {
  stop("Negative uncertainty is invalid.")
}
valid_se <- plot_data$n >= 2 & is.finite(plot_data$sd_RLU) & is.finite(plot_data$se_RLU)
stopifnot(isTRUE(all.equal(plot_data$se_RLU[valid_se],
                          plot_data$sd_RLU[valid_se] / sqrt(plot_data$n[valid_se]),
                          tolerance = 1e-12)))

condition_order <- c("Col-0 + ddH₂O", "Col-0 + Flagellin22", "spe2 + ddH₂O", "spe2 + Flagellin22")
colours <- stats::setNames(c("#009E73", "#D55E00", "#0072B2", "#CC79A7"), condition_order)
if (!setequal(unique(plot_data$condition), condition_order)) stop("Review condition order and colours.")
# Complete the observed time grid so missing rows become visible line breaks.
time_grid <- sort(unique(plot_data$time_min))
complete_grid <- expand.grid(condition = condition_order, time_min = time_grid,
                             stringsAsFactors = FALSE)
original_key <- paste(plot_data$condition, plot_data$time_min, sep = "|")
complete_key <- paste(complete_grid$condition, complete_grid$time_min, sep = "|")
matched <- match(complete_key, original_key)
completed <- plot_data[matched, ]
completed$condition <- complete_grid$condition
completed$time_min <- complete_grid$time_min
completed$plate_id <- unique(plot_data$plate_id)
completed$replicate_unit <- "well"
completed$n[is.na(matched)] <- 0L
plot_data <- completed[order(match(completed$condition, condition_order), completed$time_min), ]
rownames(plot_data) <- NULL
plot_data$lower_se_RLU <- plot_data$mean_RLU - plot_data$se_RLU
plot_data$upper_se_RLU <- plot_data$mean_RLU + plot_data$se_RLU
plot_data$segment <- ave(as.integer(!is.finite(plot_data$mean_RLU)), plot_data$condition,
                         FUN = cumsum)

input_checks <- c(
  paste("PASS:", nrow(plot_data), "condition/time rows;", length(condition_order), "conditions"),
  paste("PASS: time range", paste(range(time_grid), collapse = " to "), "minutes"),
  paste("PASS: n ranges from", min(plot_data$n), "to", max(plot_data$n), "wells"),
  "PASS: unique keys, finite time values, numeric summaries, and SE = SD / sqrt(n)",
  "PASS: full condition labels, named colour mapping, and true measurement times retained",
  "LIMITATION: uncertainty is descriptive across wells; biological replicate identities unknown"
)
cat(paste(input_checks, collapse = "\n"), "\n")
if (check_only) quit(status = 0)

missing_packages <- c("ggplot2", "ggpubr")[!vapply(c("ggplot2", "ggpubr"),
                                                 requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing required plotting packages: ", paste(missing_packages, collapse = ", "))
output_names <- c("ros_timecourse.png", "ros_timecourse.pdf", "ros_timecourse.rds",
                  "plot_data.csv", "plot_settings.R", "plot_caption.txt",
                  "plot_validation.txt", "plot_sessionInfo.txt")
if (any(file.exists(file.path(output, output_names)))) stop("Plot outputs already exist; choose a new output directory.")
if (!dir.exists(output) && !dir.create(output, recursive = TRUE)) stop("Cannot create output directory.")

plot_data$condition <- factor(plot_data$condition, levels = condition_order)
finite_means <- plot_data[is.finite(plot_data$mean_RLU), ]
uncertainty <- plot_data[plot_data$n >= 2 & is.finite(plot_data$lower_se_RLU) &
                           is.finite(plot_data$upper_se_RLU), ]
n_labels <- vapply(condition_order, function(condition) {
  n <- range(plot_data$n[plot_data$condition == condition])
  if (n[1] == n[2]) as.character(n[1]) else paste(n, collapse = "-")
}, character(1))
legend_labels <- paste0(condition_order, " (n = ", n_labels, ")")
y_range <- range(c(0, finite_means$mean_RLU, uncertainty$lower_se_RLU,
                   uncertainty$upper_se_RLU), finite = TRUE)
caption <- paste(
  "Raw ROS-associated luminescence from gp2, measured every 2 min from 0 to 120 min.",
  "Lines show treatment-condition means; error bars show +/- SE across 12 wells per condition.",
  "Treatments are ddH₂O or Flagellin22 in Col-0 and spe2_No background correction or normalization.",
  "Biological/technical replicate identities are unavailable; uncertainty is descriptive across wells.",
  "No hypothesis tests or significance annotations were applied."
)

p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = time_min, y = mean_RLU,
                                            colour = condition, group = condition)) +
  ggplot2::geom_errorbar(data = uncertainty,
                        ggplot2::aes(ymin = lower_se_RLU, ymax = upper_se_RLU),
                        width = 0.5, linewidth = 0.25, alpha = 0.55, show.legend = FALSE) +
  ggplot2::geom_line(data = finite_means,
                     ggplot2::aes(group = interaction(condition, segment)), linewidth = 0.65) +
  ggplot2::scale_colour_manual(values = colours, breaks = condition_order, labels = chemical_labels(legend_labels),
                               drop = FALSE) +
  ggplot2::scale_x_continuous(breaks = seq(0, 120, by = 20), expand = ggplot2::expansion(mult = 0.02)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.06))) +
  ggplot2::coord_cartesian(ylim = y_range) +
  ggplot2::labs(title = "ROS time course", subtitle = "Raw luminescence | mean +/- SE across wells",
                 x = "Time (min)", y = "Luminescence (RLU)", colour = NULL,
                 caption = "Error bars: SE across wells. Biological replicate identities are unavailable.") +
  ggpubr::theme_pubr(base_size = 10, base_family = "sans") +
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8),
                 plot.title = ggplot2::element_text(size = 12, face = "bold"),
                 plot.subtitle = ggplot2::element_text(size = 9),
                 plot.caption = ggplot2::element_text(size = 7, hjust = 0),
                 plot.margin = ggplot2::margin(7, 10, 7, 7)) +
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE))

# Verify rendered layer coordinates against the source means and error bounds.
built <- ggplot2::ggplot_build(p)
stopifnot(nrow(built$data[[1L]]) == nrow(uncertainty),
          nrow(built$data[[2L]]) == nrow(finite_means),
          length(unique(built$data[[2L]]$colour)) == length(condition_order))
for (i in seq_len(nrow(finite_means))) {
  d <- finite_means[i, ]
  rendered <- built$data[[2L]]
  selected <- rendered$x == d$time_min & rendered$colour == colours[as.character(d$condition)]
  stopifnot(sum(selected) == 1L,
            isTRUE(all.equal(rendered$y[selected], d$mean_RLU, check.attributes = FALSE)))
}
for (i in seq_len(nrow(uncertainty))) {
  d <- uncertainty[i, ]
  rendered <- built$data[[1L]]
  selected <- rendered$x == d$time_min & rendered$colour == colours[as.character(d$condition)]
  stopifnot(sum(selected) == 1L,
            isTRUE(all.equal(rendered$ymin[selected], d$lower_se_RLU, check.attributes = FALSE)),
            isTRUE(all.equal(rendered$ymax[selected], d$upper_se_RLU, check.attributes = FALSE)))
}

ggplot2::ggsave(file.path(output, "ros_timecourse.png"), plot = p, width = 180, height = 120,
                units = "mm", dpi = 300, bg = "white")
ggplot2::ggsave(file.path(output, "ros_timecourse.pdf"), plot = p, width = 180, height = 120,
                units = "mm", device = grDevices::cairo_pdf, bg = "white")
saveRDS(p, file.path(output, "ros_timecourse.rds"))
utils::write.csv(plot_data, file.path(output, "plot_data.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
writeLines(caption, file.path(output, "plot_caption.txt"))
settings <- list(
  stage = "3_plot-ros-timecourse", input = normalizePath(input, winslash = "/"),
  input_md5 = unname(tools::md5sum(input)),
  skill = "skills/analyze-ros-timecourse/3_plot-ros-timecourse.md",
  processing = "Raw RLU; no background correction or normalization",
  condition_order = condition_order, colours = colours, replicate_unit = "well",
  uncertainty = "Mean +/- SE; descriptive across wells", n_per_condition = n_labels,
  time_unit = "min", response_unit = "RLU", time_range_min = range(time_grid),
  dimensions_mm = c(width = 180, height = 120), png_dpi = 300,
  package_library = .libPaths(),
  packages = vapply(c("ggplot2", "ggpubr"), function(pkg) as.character(utils::packageVersion(pkg)), character(1)),
  R_version = R.version.string, generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
dput(settings, file.path(output, "plot_settings.R"))
writeLines(capture.output(utils::sessionInfo()), file.path(output, "plot_sessionInfo.txt"))
stopifnot(inherits(readRDS(file.path(output, "ros_timecourse.rds")), "ggplot"),
          nrow(utils::read.csv(file.path(output, "plot_data.csv"), fileEncoding = "UTF-8")) == nrow(plot_data),
          all(file.info(file.path(output, setdiff(output_names, "plot_validation.txt")))$size > 0))
validation <- c(input_checks,
                "PASS: rendered line coordinates and SE bounds match all input summaries",
                "PASS: PNG, vector PDF, RDS, plot data, caption, code, and settings saved",
                "NOTE: inspect the saved PNG visually before declaring publication readiness")
writeLines(validation, file.path(output, "plot_validation.txt"))
cat("OUTPUT:", normalizePath(output, winslash = "/"), "\n")
