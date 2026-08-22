#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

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
if (!any(systemfonts::font_info("Arial")$name == "ArialMT")) {
  stop("Arial did not resolve to the required ArialMT PostScript font.")
}

source_path <- file.path(data_dir, "Figure1-F_database_site_counts.tsv")
heatmap <- fread(source_path, encoding = "UTF-8")
required_columns <- c(
  "row_rank", "modification_label", "mod_key", "database_rank",
  "database", "unique_site_count", "snapshot_time"
)
missing_columns <- setdiff(required_columns, names(heatmap))
if (length(missing_columns)) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}
if (nrow(heatmap) != 150L || uniqueN(heatmap$mod_key) != 25L ||
    uniqueN(heatmap$database) != 6L) {
  stop("Figure 1F must contain 25 modifications × 6 databases.")
}
if (anyDuplicated(heatmap, by = c("mod_key", "database"))) {
  stop("Duplicate heatmap cells detected.")
}
if (any(!is.finite(heatmap$unique_site_count) | heatmap$unique_site_count < 0)) {
  stop("All site counts must be finite and non-negative.")
}

database_order <- c("AcylationDB", "CPLM", "dbPTM", "iPTM", "SwissPalm", "UniProt")
database_labels <- setNames(database_order, database_order)
row_labels <- unique(heatmap[order(row_rank), .(row_rank, modification_label)])
heatmap[, database := factor(database, levels = database_order)]
heatmap[, modification_label := factor(
  modification_label,
  levels = rev(row_labels$modification_label)
)]

# User-specified Excel-series red is used for the quantitative high end. The
# white-to-red sequential scale encodes raw unique-site counts after log1p
# transformation, preserving true zeros without adding a pseudo-count label.
excel_red <- "#AA4643"
column_axis_text_size_pt <- 14
row_axis_text_size_pt <- 17
legend_text_size_pt <- 14
tile_border_pt <- 0.6
max_count <- max(heatmap$unique_site_count)
scale_max <- 100000
if (max_count > scale_max) {
  stop(sprintf("Observed site count (%s) exceeds the fixed 100K colour-scale maximum.", max_count))
}
candidate_breaks <- c(0, 10, 100, 1000, 10000, 100000)
legend_breaks <- candidate_breaks[candidate_breaks <= scale_max]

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

figure_1f <- ggplot(
  heatmap,
  aes(x = database, y = modification_label, fill = unique_site_count)
) +
  geom_tile(colour = "black", linewidth = tile_border_pt, width = 1, height = 1) +
  scale_x_discrete(
    position = "top", expand = c(0, 0), drop = FALSE,
    labels = database_labels
  ) +
  scale_y_discrete(expand = c(0, 0), drop = FALSE) +
  scale_fill_gradient(
    low = "#FFFFFF",
    high = excel_red,
    trans = "log1p",
    limits = c(0, scale_max),
    breaks = legend_breaks,
    labels = short_number,
    name = "Unique\nsites",
    guide = guide_colorbar(
      direction = "vertical",
      title.position = "top",
      title.hjust = 0.5,
      label.position = "right",
      barwidth = grid::unit(4.2, "mm"),
      barheight = grid::unit(82, "mm"),
      ticks = TRUE,
      frame.colour = "black",
      frame.linewidth = tile_border_pt
    )
  ) +
  labs(x = NULL, y = NULL) +
  theme_void(base_size = 13) +
  theme(
    # Do not override the device family here. The PDF device is ArialMT and
    # Text inherits the active Arial/ArialMT graphics-device family.
    text = element_text(colour = "black", lineheight = 1),
    axis.text.x = element_text(
      size = column_axis_text_size_pt, face = "bold", colour = "black",
      angle = 55, hjust = 0, vjust = 0.5,
      margin = margin(b = -11.8, unit = "mm")
    ),
    axis.text.y = element_text(
      size = row_axis_text_size_pt, colour = "black",
      hjust = 1, vjust = 0.5, lineheight = 1,
      margin = margin(r = 0.7, unit = "mm")
    ),
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.just = "center",
    legend.justification = "center",
    legend.title = element_text(
      size = legend_text_size_pt, face = "bold", colour = "black",
      lineheight = 0.9, hjust = 0.5
    ),
    legend.text = element_text(size = legend_text_size_pt, colour = "black"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 1.5, unit = "mm"),
    legend.box.spacing = grid::unit(1.2, "mm"),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    plot.margin = margin(14, 4, 4, 4, unit = "mm")
  )

# Preserve the approved 190 x 240 mm working canvas; this panel is renamed only.
width_mm <- 190
height_mm <- 240
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
output_base <- file.path(figure_dir, "Figure1-F_database_site_heatmap")

grDevices::pdf(
  paste0(output_base, ".pdf"), width = width_in, height = height_in,
  family = "ArialMT", onefile = TRUE, useDingbats = FALSE
)
print(figure_1f)
dev.off()

ragg::agg_png(
  paste0(output_base, ".png"), width = width_mm, height = height_mm,
  units = "mm", res = 300, background = "white"
)
print(figure_1f)
dev.off()

message("Created renamed Figure 1F PDF/PNG outputs in: ", figure_dir)
