#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript.")
script_path <- normalizePath(
  gsub("~+~", " ", sub("^--file=", "", script_arg[[1]]), fixed = TRUE),
  mustWork = TRUE
)
project_dir <- dirname(dirname(script_path))
data_dir <- file.path(project_dir, "data")
figure_dir <- file.path(project_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("ragg", "systemfonts")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

font_family <- "Arial"
font_postscript <- "ArialMT"
arial <- systemfonts::font_info(font_family)
if (!any(arial$name == font_postscript)) {
  stop("Arial did not resolve to the required ArialMT PostScript font.")
}

input_path <- file.path(data_dir, "Figure1-B_dataset_counts.tsv")
if (!file.exists(input_path)) stop("Missing source data: ", input_path)

d <- fread(input_path, na.strings = "NA", encoding = "UTF-8")
required_columns <- c("dataset_id", "protein_count", "site_count", "snapshot_date")
missing_columns <- setdiff(required_columns, names(d))
if (length(missing_columns)) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}
if (nrow(d) != 254L) stop("Expected exactly 254 datasets; found ", nrow(d), ".")
if (anyDuplicated(d$dataset_id)) stop("Duplicate dataset IDs detected.")
if (any(!is.finite(d$protein_count) | d$protein_count <= 0)) {
  stop("All protein counts must be positive finite values.")
}
if (any(!is.finite(d$site_count) | d$site_count <= 0)) {
  stop("All site counts must be positive finite values.")
}
if (any(d$site_count < d$protein_count)) {
  stop("At least one dataset has fewer identified sites than identified proteins.")
}

setorder(d, dataset_id)
set.seed(20260809)
d[, point_offset := runif(.N, min = -0.13, max = 0.13)]
d[, `:=`(
  protein_log2p1 = log2(protein_count + 1),
  site_log2p1 = log2(site_count + 1),
  protein_plot_x = 1 + point_offset,
  site_plot_x = 2 + point_offset,
  protein_metric_definition = "Distinct non-empty UniProt IDs among QC-passed rows",
  site_metric_definition = "Distinct UniProt ID + residue-position pairs among QC-passed rows"
)]

source_columns <- c(
  "dataset_id", "protein_count", "site_count", "protein_log2p1", "site_log2p1", "point_offset",
  "protein_plot_x", "site_plot_x", "protein_metric_definition",
  "site_metric_definition", "snapshot_date"
)
fwrite(
  d[, ..source_columns],
  file.path(data_dir, "Figure1-B_dataset_paired_source.tsv"),
  sep = "\t", quote = TRUE, na = "NA"
)

paired_lines <- d[, .(
  dataset_id,
  x = protein_plot_x,
  xend = site_plot_x,
  protein_count,
  site_count,
  protein_log2p1,
  site_log2p1
)]

long <- rbindlist(list(
  d[, .(
    dataset_id,
    metric = "Identified proteins",
    metric_x = 1,
    plot_x = protein_plot_x,
    count = protein_count,
    log2p1_count = protein_log2p1
  )],
  d[, .(
    dataset_id,
    metric = "Identified sites",
    metric_x = 2,
    plot_x = site_plot_x,
    count = site_count,
    log2p1_count = site_log2p1
  )]
))
long[, metric := factor(metric, levels = c("Identified proteins", "Identified sites"))]

raw_box_statistics <- function(x) {
  q <- quantile(x, probs = c(0.25, 0.50, 0.75), names = FALSE, type = 7)
  iqr <- q[[3]] - q[[1]]
  lower_limit <- q[[1]] - 1.5 * iqr
  upper_limit <- q[[3]] + 1.5 * iqr
  c(
    minimum = min(x),
    lower_whisker = min(x[x >= lower_limit]),
    q1 = q[[1]],
    median = q[[2]],
    q3 = q[[3]],
    upper_whisker = max(x[x <= upper_limit]),
    maximum = max(x)
  )
}

raw_stats <- long[, as.list(raw_box_statistics(count)), by = .(metric, metric_x)]
stat_names <- c("minimum", "lower_whisker", "q1", "median", "q3", "upper_whisker", "maximum")
setnames(raw_stats, stat_names, paste0("raw_", stat_names))

box_stats <- long[, as.list(raw_box_statistics(log2p1_count)), by = .(metric, metric_x)]
box_stats <- merge(box_stats, raw_stats, by = c("metric", "metric_x"), sort = FALSE)
box_stats[, n := d[, uniqueN(dataset_id)]]
setcolorder(
  box_stats,
  c(
    "metric", "metric_x", "n",
    "raw_minimum", "raw_lower_whisker", "raw_q1", "raw_median", "raw_q3", "raw_upper_whisker", "raw_maximum",
    "minimum", "lower_whisker", "q1", "median", "q3", "upper_whisker", "maximum"
  )
)
fwrite(
  box_stats,
  file.path(data_dir, "Figure1-B_dataset_paired_summary.tsv"),
  sep = "\t", quote = FALSE
)

palette_fill <- c(
  "Identified proteins" = "#E5B7B5",
  "Identified sites" = "#AA4643"
)
palette_outline <- c(
  "Identified proteins" = "#AA4643",
  "Identified sites" = "#75312F"
)
neutral <- c(dark = "#292929", mid = "#7A7A7A", light = "#D9D9D9")

theme_paired_box <- function() {
  theme_classic(base_size = 8, base_family = font_family) +
    theme(
      text = element_text(
        family = font_family, size = 8, colour = neutral[["dark"]], lineheight = 1
      ),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 9, colour = "black", margin = margin(r = 2.0, unit = "mm")),
      axis.text.x = element_text(size = 8.5, colour = "black", margin = margin(t = 1.1, unit = "mm")),
      axis.text.y = element_text(size = 8, colour = "black"),
      axis.line.x = element_line(linewidth = 0.55, colour = "black"),
      axis.line.y = element_line(linewidth = 0.55, colour = "black"),
      axis.ticks = element_line(linewidth = 0.55, colour = "black"),
      axis.ticks.x = element_blank(),
      axis.ticks.length = grid::unit(0.65, "mm"),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none",
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(3.0, 3.2, 2.7, 3.0, unit = "mm")
    )
}

p <- ggplot() +
  geom_segment(
    data = paired_lines,
    aes(x = x, xend = xend, y = protein_log2p1, yend = site_log2p1),
    linewidth = 0.28,
    colour = neutral[["mid"]],
    alpha = 0.13,
    lineend = "round"
  ) +
  geom_boxplot(
    data = box_stats,
    aes(
      x = metric_x,
      ymin = lower_whisker,
      lower = q1,
      middle = median,
      upper = q3,
      ymax = upper_whisker,
      group = metric,
      fill = metric
    ),
    stat = "identity",
    width = 0.36,
    colour = neutral[["dark"]],
    linewidth = 0.48,
    alpha = 0.80,
    outlier.shape = NA
  ) +
  geom_point(
    data = long,
    aes(x = plot_x, y = log2p1_count, fill = metric, colour = metric),
    shape = 21,
    size = 1.20,
    stroke = 0.25,
    alpha = 0.62
  ) +
  annotate(
    "text", x = 1.5, y = 16.25,
    label = sprintf("Paired datasets (n = %s)", comma(nrow(d))),
    size = 7.2 / ggplot2::.pt,
    colour = neutral[["dark"]]
  ) +
  scale_fill_manual(values = palette_fill) +
  scale_colour_manual(values = palette_outline) +
  scale_x_continuous(
    breaks = c(1, 2),
    labels = c("Identified\nproteins", "Identified\nsites"),
    limits = c(0.66, 2.34),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    breaks = c(0, 5, 10, 15),
    labels = label_number(accuracy = 1),
    limits = c(0, 16.5),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(y = "log2(count + 1)") +
  coord_cartesian(clip = "off") +
  theme_paired_box()

inherit_pdf_device_font <- function(plot) {
  pdf_plot <- plot + theme(text = element_text(family = ""))
  for (theme_name in names(pdf_plot$theme)) {
    if (inherits(pdf_plot$theme[[theme_name]], "element_text")) {
      pdf_plot$theme[[theme_name]]$family <- ""
    }
  }
  built_probe <- ggplot_build(pdf_plot)
  for (i in seq_along(pdf_plot$layers)) {
    if (
      "family" %in% names(pdf_plot$layers[[i]]$aes_params) ||
      "family" %in% names(built_probe$data[[i]])
    ) {
      pdf_plot$layers[[i]]$aes_params$family <- ""
    }
    if ("family" %in% names(pdf_plot$layers[[i]]$geom_params)) {
      pdf_plot$layers[[i]]$geom_params$family <- ""
    }
  }
  pdf_plot
}

width_mm <- 82
height_mm <- 85
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
output_base <- file.path(figure_dir, "Figure1-B_dataset_paired_box")

pdf_path <- paste0(output_base, ".pdf")
grDevices::pdf(
  pdf_path, width = width_in, height = height_in,
  family = font_postscript, onefile = TRUE, useDingbats = FALSE, bg = "white"
)
print(inherit_pdf_device_font(p))
dev.off()

ragg::agg_png(
  paste0(output_base, ".png"), width = width_mm, height = height_mm,
  units = "mm", res = 300, background = "white"
)
print(p)
dev.off()

pdf_strings <- system2("strings", shQuote(pdf_path), stdout = TRUE, stderr = FALSE)
pdf_font_ok <-
  any(grepl("/FontName /ArialMT", pdf_strings, fixed = TRUE)) &&
  any(grepl("/BaseFont /ArialMT", pdf_strings, fixed = TRUE)) &&
  any(grepl("/Subtype /Type1", pdf_strings, fixed = TRUE)) &&
  !any(grepl("[A-Z]{6}\\+ArialMT", pdf_strings))
if (!pdf_font_ok) stop("Direct, non-subset Type 1 ArialMT entries were not confirmed in the PDF.")

message("Created final Figure 1B PDF/PNG outputs in: ", figure_dir)
