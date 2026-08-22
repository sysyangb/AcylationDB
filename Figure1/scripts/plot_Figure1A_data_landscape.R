#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
options(warn = 1)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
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

font_postscript <- "ArialMT"
if (!any(systemfonts::font_info("Arial")$name == font_postscript)) {
  stop("Arial did not resolve to the required ArialMT PostScript font.")
}

data_path <- file.path(data_dir, "Figure1-A_landscape_final.tsv")
landscape <- fread(data_path, encoding = "UTF-8")

required_columns <- c(
  "modification", "mod_key", "site_count", "protein_count",
  "acylationdb_proteomics_sites", "literature_disease_enzyme_sites",
  "external_database_supplement_sites", "dataset_count",
  "Cancer", "Disease", "Health", "snapshot_time"
)
missing_columns <- setdiff(required_columns, names(landscape))
if (length(missing_columns)) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}
if (anyDuplicated(landscape$modification)) {
  stop("Duplicate modification rows detected in Figure1-A landscape source.")
}
if (any(!is.finite(landscape$site_count) | landscape$site_count <= 0)) {
  stop("All site counts must be finite and greater than zero before log2 transformation.")
}
if (any(!is.finite(landscape$protein_count) | landscape$protein_count <= 0)) {
  stop("All protein counts must be finite and greater than zero before log2 transformation.")
}

# Figure-level exclusion requested for the final 25-modification landscape.
# The four-database freeze remains unchanged so the excluded record is still
# retained in the auditable mother table.
excluded_mod_keys <- "n-terminal formylmethionine"
excluded_rows <- landscape[mod_key %chin% excluded_mod_keys]
if (nrow(excluded_rows) != length(excluded_mod_keys)) {
  stop("Expected exactly one row for each Figure 1A display exclusion.")
}
landscape <- landscape[!mod_key %chin% excluded_mod_keys]
if (nrow(landscape) != 25L) {
  stop("Figure 1A must contain exactly 25 displayed modification types.")
}

landscape[, evidence_sum :=
  acylationdb_proteomics_sites + literature_disease_enzyme_sites +
    external_database_supplement_sites]
landscape[, dataset_sum := Cancer + Disease + Health]
if (any(landscape$evidence_sum != landscape$site_count)) {
  stop("Evidence-class counts do not sum to site_count for every modification.")
}
if (any(landscape$dataset_sum != landscape$dataset_count)) {
  stop("Cancer/Disease/Health tissueType counts do not sum to dataset_count for every modification.")
}

# User-specified Excel-series palette. All plotted data layers use these exact
# colours; no supplementary colours are introduced.
excel <- c(
  red = "#AA4643",
  blue = "#4572A7",
  green = "#89A54E",
  purple = "#71588F",
  light_blue = "#4198AF",
  yellow = "#DB843D",
  pale_blue = "#93A9CF"
)

# Figure 1A retains the approved compact 195 x 90 mm landscape geometry.
compact_mode <- TRUE
base_text_pt <- if (compact_mode) 6.5 else 9.5
y_text_pt <- if (compact_mode) 7.5 else 12
x_text_pt <- if (compact_mode) 9 else 10
axis_title_pt <- if (compact_mode) 10 else 12
legend_text_pt <- if (compact_mode) 7.5 else 10

short_number <- function(x) {
  out <- ifelse(
    abs(x) >= 1e6,
    paste0(number(x / 1e6, accuracy = 0.1, trim = TRUE), "M"),
    ifelse(
      abs(x) >= 1e3,
      paste0(number(x / 1e3, accuracy = 0.1, trim = TRUE), "K"),
      number(x, accuracy = 1, big.mark = ",", trim = TRUE)
    )
  )
  sub("\\.0(?=[KM]$)", "", out, perl = TRUE)
}

pad_axis_endpoints <- function(labels, left_pad = 0L, right_pad = 0L) {
  labels <- as.character(labels)
  if (length(labels) && left_pad > 0L) {
    labels[[1]] <- paste0(strrep("\u00A0", left_pad), labels[[1]])
  }
  if (length(labels) && right_pad > 0L) {
    labels[[length(labels)]] <- paste0(
      labels[[length(labels)]], strrep("\u00A0", right_pad)
    )
  }
  labels
}

landscape[, modification_label := fcase(
  mod_key == "β-hydroxybutyrylation", "Beta-Hydroxybutyrylation",
  abbreviation == "Mfo", "N-term formyl-Met",
  default = modification
)]
landscape[, modification_label := factor(
  modification_label,
  levels = rev(modification_label)
)]
landscape[, `:=`(
  site_plot = log2(site_count + 1),
  protein_plot = log2(protein_count + 1)
)]
log2_axis_breaks <- c(0, 5, 10, 15)

theme_landscape <- function(show_y = FALSE) {
  theme_classic(base_size = base_text_pt, base_family = "Arial") +
    theme(
      text = element_text(
        family = "Arial", size = base_text_pt,
        colour = "black", lineheight = 1
      ),
      axis.title.x = element_text(
        size = axis_title_pt, colour = "black",
        margin = margin(t = if (compact_mode) 0.7 else 1.5, unit = "mm")
      ),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = x_text_pt, colour = "black"),
      axis.text.y = if (show_y) {
        element_text(
          size = y_text_pt, colour = "black",
          margin = margin(r = if (compact_mode) 0.35 else 0.7, unit = "mm")
        )
      } else {
        element_blank()
      },
      axis.line = element_line(linewidth = if (compact_mode) 0.55 else 0.8, colour = "black"),
      axis.line.y = element_line(linewidth = if (compact_mode) 0.55 else 0.8, colour = "black"),
      axis.ticks = element_line(linewidth = if (compact_mode) 0.55 else 0.8, colour = "black"),
      axis.ticks.y = if (show_y) element_line(linewidth = if (compact_mode) 0.55 else 0.8, colour = "black") else element_blank(),
      axis.ticks.length.x = grid::unit(if (compact_mode) 0.55 else 0.9, "mm"),
      axis.ticks.length.y = grid::unit(if (compact_mode) 0.55 else 0.9, "mm"),
      panel.grid = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = legend_text_pt, colour = "black"),
      legend.key = element_blank(),
      legend.key.height = grid::unit(if (compact_mode) 2.2 else 3.6, "mm"),
      legend.key.width = grid::unit(if (compact_mode) 2.6 else 4.0, "mm"),
      legend.spacing.x = grid::unit(0.25, "mm"),
      legend.spacing.y = grid::unit(0, "mm"),
      legend.box.spacing = grid::unit(0.8, "mm"),
      legend.margin = margin(0, 0, 0, 0, unit = "mm"),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(
        if (compact_mode) 1.0 else 2.5,
        if (compact_mode) 1.0 else 2,
        if (compact_mode) 0.4 else 1,
        if (compact_mode) 1.0 else 2,
        unit = "mm"
      )
    )
}

shared_y <- scale_y_discrete(drop = FALSE, expand = expansion(add = 0.32))

p_sites <- ggplot(landscape, aes(site_plot, modification_label)) +
  geom_segment(
    aes(x = 0, xend = site_plot, yend = modification_label),
    colour = excel[["pale_blue"]], linewidth = 1.15,
    lineend = "round"
  ) +
  geom_point(
    shape = 21, size = 2.35, stroke = 0.55,
    fill = excel[["blue"]], colour = excel[["blue"]]
  ) +
  scale_x_continuous(
    breaks = log2_axis_breaks,
    labels = pad_axis_endpoints(as.character(log2_axis_breaks), right_pad = 2L),
    limits = c(0, max(landscape$site_plot) + 0.75),
    expand = expansion(mult = c(0, 0))
  ) +
  shared_y +
  labs(x = "Log2(Sites + 1)", y = NULL) +
  theme_landscape(show_y = TRUE) +
  theme(
    plot.margin = margin(2.5, 1.8, 1, 2.5, unit = "mm")
  )

evidence_long <- melt(
  landscape,
  id.vars = c("modification", "modification_label"),
  measure.vars = c(
    "acylationdb_proteomics_sites",
    "literature_disease_enzyme_sites",
    "external_database_supplement_sites"
  ),
  variable.name = "evidence_class",
  value.name = "n"
)
evidence_long[, evidence_class := factor(
  evidence_class,
  levels = c(
    "acylationdb_proteomics_sites",
    "literature_disease_enzyme_sites",
    "external_database_supplement_sites"
  ),
  labels = c(
    "AcylationDB proteomics",
    "Literature/disease/enzyme",
    "External DB supplement"
  )
)]

p_evidence <- ggplot(
  evidence_long,
  aes(n, modification_label, fill = evidence_class)
) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.68, colour = NA) +
  scale_x_continuous(
    breaks = seq(0, 1, 0.5),
    labels = pad_axis_endpoints(c("0%", "50%", "100%"), left_pad = 4L, right_pad = 4L),
    expand = expansion(add = c(0, 0.035))
  ) +
  scale_fill_manual(
    values = c(
      "AcylationDB proteomics" = excel[["red"]],
      "Literature/disease/enzyme" = excel[["blue"]],
      "External DB supplement" = excel[["green"]]
    ),
    breaks = c(
      "AcylationDB proteomics",
      "Literature/disease/enzyme",
      "External DB supplement"
    ),
    drop = FALSE,
    guide = guide_legend(order = 1, ncol = 1, byrow = TRUE)
  ) +
  shared_y +
  labs(x = "Site evidence", y = NULL, fill = NULL) +
  theme_landscape(show_y = FALSE) +
  theme(
    legend.position = "top",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.justification = "left",
    plot.margin = margin(2.5, 0.6, 1, 1.8, unit = "mm")
  )

p_proteins <- ggplot(landscape, aes(protein_plot, modification_label)) +
  geom_col(width = 0.68, fill = excel[["pale_blue"]], colour = NA) +
  scale_x_continuous(
    breaks = log2_axis_breaks,
    labels = pad_axis_endpoints(
      as.character(log2_axis_breaks), left_pad = 2L, right_pad = 2L
    ),
    limits = c(0, max(15.25, max(landscape$protein_plot) + 0.75)),
    expand = expansion(mult = c(0, 0))
  ) +
  shared_y +
  labs(x = "Log2(Proteins + 1)", y = NULL) +
  theme_landscape(show_y = FALSE) +
  theme(
    plot.margin = margin(2.5, 0.6, 1, 0.6, unit = "mm")
  )

dataset_long <- melt(
  landscape,
  id.vars = c("modification", "modification_label"),
  measure.vars = c("Cancer", "Disease", "Health"),
  variable.name = "tissue_type",
  value.name = "n"
)
dataset_long[, tissue_type := factor(
  tissue_type,
  levels = c("Cancer", "Disease", "Health"),
  labels = c("Cancer", "Disease", "Normal")
)]
dataset_long[, stack_order := match(
  as.character(tissue_type),
  c("Cancer", "Disease", "Normal")
)]
setorder(dataset_long, modification_label, stack_order)
dataset_long[, x_end_raw := cumsum(n), by = modification_label]
dataset_long[, x_start_raw := shift(x_end_raw, fill = 0), by = modification_label]
dataset_long[, `:=`(
  x_mid_raw = (x_start_raw + x_end_raw) / 2,
  x_width_raw = x_end_raw - x_start_raw
)]
dataset_axis_max <- ceiling(max(landscape$dataset_count) / 20) * 20

p_datasets <- ggplot(
  dataset_long,
  aes(x_mid_raw, modification_label, fill = tissue_type)
) +
  geom_tile(aes(width = x_width_raw), height = 0.68, colour = NA) +
  scale_x_continuous(
    breaks = seq(0, dataset_axis_max, by = 20),
    labels = function(x) pad_axis_endpoints(short_number(x), left_pad = 4L),
    limits = c(0, dataset_axis_max),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    values = c(
      Cancer = excel[["purple"]],
      Disease = excel[["yellow"]],
      Normal = excel[["light_blue"]]
    ),
    breaks = c("Cancer", "Disease", "Normal"),
    drop = FALSE,
    guide = guide_legend(order = 2, ncol = 1, byrow = TRUE)
  ) +
  shared_y +
  labs(x = "Datasets", y = NULL, fill = NULL) +
  theme_landscape(show_y = FALSE) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.025),
    legend.justification = c(1, 0),
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.just = "right",
    plot.margin = margin(2.5, 2.0, 1, 0.6, unit = "mm")
  )

figure_1a <-
  p_sites + p_evidence + p_proteins + p_datasets +
    plot_layout(
      widths = c(1.25, 1.70, 1.70, 1.70),
      guides = "keep"
    )

width_mm <- 195
height_mm <- 90
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
output_base <- file.path(figure_dir, "Figure1-A_data_landscape")

pdf_figure <- figure_1a & theme(text = element_text(family = ""))
png_figure <- figure_1a & theme(text = element_text(family = "Arial"))

grDevices::pdf(
  paste0(output_base, ".pdf"), width = width_in, height = height_in,
  family = font_postscript, onefile = TRUE, useDingbats = FALSE, bg = "white"
)
print(pdf_figure)
dev.off()

ragg::agg_png(
  paste0(output_base, ".png"), width = width_mm, height = height_mm,
  units = "mm", res = 300, background = "white"
)
print(png_figure)
dev.off()

message("Created final Figure 1A PDF/PNG outputs in: ", figure_dir)
