#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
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
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
if (!any(systemfonts::font_info("Arial")$name == "ArialMT")) {
  stop("Arial did not resolve to the required ArialMT PostScript font.")
}

ranking <- fread(file.path(data_dir, "Figure1-E_top20_regulator_ranking.tsv"))
relations <- fread(file.path(data_dir, "Figure1-E_regulator_relation_summary.tsv"))
mod_ranking <- fread(file.path(data_dir, "Figure1-E_modification_ranking.tsv"))

selected <- ranking[selected_top20 == TRUE]
stopifnot(selected[, .N, by = regulator_type][, all(N == 20L)])
mods <- mod_ranking[selected_display == TRUE, modification_code]
preferred_mod_order <- c(
  "Kac", "Kla", "Ksuc", "Kcr", "Kpr", "Kbhb", "Khib", "Kglu",
  "Kbu", "Kbz", "Kmea", "Kmal", "Cpal", "Kmyr", "Koct"
)
mods <- preferred_mod_order[preferred_mod_order %chin% mods]
stopifnot(length(mods) == 15L)
selected_keys <- selected[, .(regulator_type, regulator)]
observed_all <- relations[selected_keys, on = .(regulator_type, regulator), nomatch = 0L][
  modification_code %chin% mods
]
max_evidence <- max(observed_all$evidence_records)
max_pmids <- max(observed_all$independent_pmids)
size_breaks_global <- c(1, 5, 20, 50, 80)
size_breaks_global <- size_breaks_global[size_breaks_global <= max_evidence]

palette <- c(
  red = "#AA4643",
  blue = "#4572A7",
  green = "#89A54E",
  purple = "#71588F",
  light_blue = "#4198AF",
  yellow = "#DB843D",
  pale_blue = "#93A9CF",
  empty = "#E7E7E7"
)

text_size_pt <- 15
axis_text_size_pt <- 14
y_axis_text_size_pt <- 10
y_axis_label_gap_mm <- 0.7
inter_panel_margin_mm <- 1.5
legend_gap_mm <- 1.2
family_gap_rows <- 0.4
bubble_max_mm <- 3.6
pdf_font_family <- "ArialMT"

theme_reference <- function() {
  theme_classic(base_size = text_size_pt) +
    theme(
      text = element_text(size = text_size_pt, colour = "black", lineheight = 1.0),
      axis.title = element_text(size = text_size_pt, colour = "black"),
      axis.text = element_text(size = text_size_pt, colour = "black"),
      axis.line = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks.length = grid::unit(1.8, "mm"),
      legend.title = element_text(
        size = text_size_pt, face = "plain", hjust = 0,
        margin = margin(r = 5, unit = "mm")
      ),
      legend.text = element_text(size = text_size_pt, hjust = 0),
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.box.background = element_blank(),
      legend.spacing.y = grid::unit(0, "mm"),
      legend.box.spacing = grid::unit(legend_gap_mm, "mm"),
      legend.margin = margin(0, 0, 0, 0, unit = "mm"),
      panel.grid = element_blank(),
      plot.title = element_text(size = 17, face = "bold", hjust = 0),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(6, 4, 6, 4, unit = "mm")
    )
}

# Final manuscript panel: retain the original solid-bubble visual language.
make_bubble_panel <- function(type, show_x_axis = TRUE) {
  rank_type <- copy(selected[regulator_type == type])
  if (type == "Writers") {
    rank_type[, display_group := fcase(
      family == "KAT/HAT", "KAT/HAT",
      family == "ZDHHC palmitoyltransferase", "ZDHHC",
      family == "N-myristoyltransferase", "NMT",
      default = "Other"
    )]
    group_levels <- c("KAT/HAT", "ZDHHC", "NMT", "Other")
  } else if (type == "Erasers") {
    rank_type[, display_group := fcase(
      family == "Sirtuin", "Sirtuins",
      family == "HDAC", "HDACs",
      default = "Depalmitoylases"
    )]
    group_levels <- c("Sirtuins", "HDACs", "Depalmitoylases")
  } else {
    rank_type[, display_group := fcase(
      family == "YEATS reader", "YEATS",
      family == "Bromodomain/PHD reader", "Bromodomain/PHD",
      default = "Other readers"
    )]
    group_levels <- c("YEATS", "Bromodomain/PHD", "Other readers")
  }
  rank_type[, group_order := match(display_group, group_levels)]
  setorder(rank_type, group_order, -global_unique_pmids, -evidence_records, regulator)
  rank_type[, y_plot := .N - seq_len(.N) + 1 + family_gap_rows * (max(group_order) - group_order)]
  point_colour <- fcase(
    type == "Writers", palette[["red"]],
    type == "Erasers", palette[["blue"]],
    default = palette[["green"]]
  )
  observed <- copy(relations[
    regulator_type == type & regulator %chin% rank_type$regulator & modification_code %chin% mods
  ])
  observed <- merge(observed, rank_type[, .(regulator, y_plot)], by = "regulator", all.x = TRUE)
  observed[, modification_plot := factor(modification_code, levels = mods)]
  observed[, type_plot := factor(type, levels = type, labels = paste0(type, " (top 20)"))]
  panel_top_margin_mm <- if (identical(type, "Writers")) 6 else inter_panel_margin_mm
  panel_bottom_margin_mm <- if (show_x_axis) legend_gap_mm else inter_panel_margin_mm
  p <- ggplot(observed, aes(modification_plot, y_plot)) +
    geom_point(
      aes(size = evidence_records),
      colour = point_colour, alpha = 0.96
    ) +
    scale_size_area(
      name = "Records", breaks = size_breaks_global,
      limits = c(1, max_evidence), max_size = bubble_max_mm
    ) +
    guides(
      size = guide_legend(
        order = 1, title.position = "left", title.hjust = 0, nrow = 1,
        override.aes = list(colour = "#666666", alpha = 1)
      )
    ) +
    facet_grid(type_plot ~ .) +
    scale_x_discrete(drop = FALSE, expand = expansion(add = 0.55)) +
    scale_y_continuous(
      breaks = rank_type$y_plot,
      labels = rank_type$regulator,
      expand = expansion(add = c(0.55, 1.35))
    ) +
    labs(x = NULL, y = NULL) +
    theme_reference() +
    theme(
      axis.text.x = element_text(size = axis_text_size_pt, angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(
        size = y_axis_text_size_pt,
        margin = margin(r = y_axis_label_gap_mm, unit = "mm")
      ),
      axis.ticks.length.y = grid::unit(1.2, "mm"),
      strip.background = element_rect(fill = "#F4F8FC", colour = "#C9DDF2", linewidth = 0.6),
      strip.text.y.right = element_text(size = text_size_pt, face = "bold", colour = point_colour),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.box.just = "center",
      legend.justification = "center",
      plot.margin = margin(
        panel_top_margin_mm, 4, panel_bottom_margin_mm, 4,
        unit = "mm"
      )
    )

  if (!show_x_axis) {
    p <- p + theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank()
    )
  }
  p
}

writer_bubbles <- make_bubble_panel("Writers", show_x_axis = FALSE)
eraser_bubbles <- make_bubble_panel("Erasers", show_x_axis = FALSE)
reader_bubbles <- make_bubble_panel("Readers", show_x_axis = TRUE)
figure_1e <- (writer_bubbles / eraser_bubbles / reader_bubbles +
  plot_layout(guides = "collect", heights = c(1, 1, 1))) &
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.box.just = "center",
    legend.justification = "center",
    legend.box.spacing = grid::unit(legend_gap_mm, "mm"),
    legend.margin = margin(0, 0, 0, 0, unit = "mm")
  )

width_mm <- 190
height_mm <- 240
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
output_base <- file.path(figure_dir, "Figure1-E_top20_writers_erasers_readers")

grDevices::pdf(
  paste0(output_base, ".pdf"), width = width_in, height = height_in,
  family = pdf_font_family, onefile = TRUE, useDingbats = FALSE
)
print(figure_1e)
dev.off()

ragg::agg_png(
  paste0(output_base, ".png"), width = width_mm, height = height_mm,
  units = "mm", res = 300, background = "white"
)
print(figure_1e)
dev.off()

source_data <- relations[
  selected_keys, on = .(regulator_type, regulator), nomatch = 0L
][modification_code %chin% mods]
source_data <- merge(
  source_data,
  selected[, .(regulator_type, regulator, global_unique_pmids, evidence_records_total = evidence_records, modification_count, family)],
  by = c("regulator_type", "regulator"), all.x = TRUE
)
fwrite(
  source_data,
  file.path(data_dir, "Figure1-E_top20_matrix_source.tsv"),
  sep = "\t", quote = FALSE, na = ""
)

message("Created renamed Figure 1E PDF/PNG outputs in: ", figure_dir)
