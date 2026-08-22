#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

required_packages <- c(
  "data.table", "ggplot2", "patchwork", "scales", "ragg", "systemfonts"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg[[1L]]), mustWork = TRUE)
project_dir <- dirname(dirname(script_path))
data_dir <- file.path(project_dir, "data")
main_figure_dir <- file.path(project_dir, "figures")
figure_dir <- file.path(project_dir, "figures", "Figure3A-teacher-revision")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Formal manuscript typography and direct Type 1 PDF export contract.
font_family <- "Arial"
font_postscript <- "ArialMT"
font_info <- systemfonts::font_info(font_family)
font_bold_info <- systemfonts::font_info(font_family, weight = "bold")
font_italic_info <- systemfonts::font_info(font_family, italic = TRUE)
font_bolditalic_info <- systemfonts::font_info(
  font_family, weight = "bold", italic = TRUE
)
if (
  !nrow(font_info) || font_info$name[[1L]] != "ArialMT" ||
    font_bold_info$name[[1L]] != "Arial-BoldMT" ||
    font_italic_info$name[[1L]] != "Arial-ItalicMT" ||
    font_bolditalic_info$name[[1L]] != "Arial-BoldItalicMT" ||
    any(!file.exists(c(
      font_info$path[[1L]], font_bold_info$path[[1L]],
      font_italic_info$path[[1L]], font_bolditalic_info$path[[1L]]
    )))
) stop("The complete ArialMT font family could not be resolved.")
if (!font_postscript %in% names(grDevices::pdfFonts())) {
  stop("The direct Type 1 ArialMT PDF family is not registered.")
}
systemfonts::register_font(
  name = font_postscript,
  plain = font_info$path[[1L]],
  bold = font_bold_info$path[[1L]],
  italic = font_italic_info$path[[1L]],
  bolditalic = font_bolditalic_info$path[[1L]]
)

source_path <- file.path(data_dir, "Figure3-A_site_source.tsv")
if (!file.exists(source_path)) stop("Missing plotting source: ", source_path)
site_source <- fread(source_path, encoding = "UTF-8")
required_columns <- c(
  "cancer_group", "mod_key", "modification", "abbreviation", "site_key",
  "gene_symbol", "differential_proteomics", "disease_literature",
  "cancer_linked_enzyme"
)
if (!all(required_columns %in% names(site_source))) {
  stop("Figure 3A source-data contract failed.")
}

proteomics_sites <- unique(
  site_source[differential_proteomics == TRUE, .(
    cancer_group, mod_key, modification, abbreviation, site_key, gene_symbol
  )],
  by = c("cancer_group", "site_key")
)
if (
  !nrow(proteomics_sites) ||
    any(!nzchar(proteomics_sites$cancer_group)) ||
    any(!nzchar(proteomics_sites$site_key)) ||
    anyDuplicated(proteomics_sites[, .(cancer_group, site_key)])
) stop("Proteomics exact-site grain is invalid.")

plot_source <- proteomics_sites[, .(
  site_count = uniqueN(site_key)
), by = .(cancer_group, mod_key, modification, abbreviation)]

# Transform each cancer-group total once, then allocate that height according
# to the untransformed modification proportions.
cancer_totals <- plot_source[, .(
  total_site_count = sum(site_count)
), by = cancer_group]
cancer_totals[, total_log2_sites_plus1 := log2(total_site_count + 1)]

plot_source <- merge(plot_source, cancer_totals, by = "cancer_group", all.x = TRUE)
plot_source[, site_fraction := site_count / total_site_count]
plot_source[, segment_height := total_log2_sites_plus1 * site_fraction]

cancer_order <- cancer_totals[
  order(-total_site_count, cancer_group), cancer_group
]
mod_order <- plot_source[, .(total = sum(site_count)), by = abbreviation][
  order(-total, abbreviation), abbreviation
]
plot_source[, `:=`(
  cancer_plot = factor(cancer_group, levels = cancer_order),
  mod_plot = factor(abbreviation, levels = mod_order),
  display_order = match(cancer_group, cancer_order)
)]

proteomics_gene_count <- uniqueN(
  site_source[differential_proteomics == TRUE & nzchar(gene_symbol), gene_symbol]
)
all_gene_count <- uniqueN(site_source[nzchar(gene_symbol), gene_symbol])
additional_gene_count <- length(setdiff(
  unique(site_source[nzchar(gene_symbol), gene_symbol]),
  unique(site_source[differential_proteomics == TRUE & nzchar(gene_symbol), gene_symbol])
))

validation <- plot_source[, .(
  total_site_count = unique(total_site_count),
  transformed_total = unique(total_log2_sites_plus1),
  summed_segment_height = sum(segment_height),
  summed_fraction = sum(site_fraction),
  modification_types = .N
), by = cancer_group]
validation[, `:=`(
  height_error = abs(summed_segment_height - transformed_total),
  fraction_error = abs(summed_fraction - 1)
)]
if (
  nrow(validation) != 9L ||
    sum(validation$total_site_count) != 20953L ||
    uniqueN(proteomics_sites$site_key) != 20032L ||
    uniqueN(plot_source$abbreviation) != 7L ||
    proteomics_gene_count != 4384L ||
    all_gene_count != 4551L ||
    additional_gene_count != 167L ||
    any(validation$height_error > 1e-12) ||
    any(validation$fraction_error > 1e-12)
) stop("Figure 3A teacher-revision validation failed.")

project_palette <- c(
  Kac = "#4E79A7", Khib = "#76B7B2", Kla = "#8B78B8",
  Kcr = "#E39A54", Ksucc = "#D96C75", Kmal = "#72A66A",
  Kbhb = "#B6992D"
)
if (!all(mod_order %in% names(project_palette))) {
  stop("Figure 3A contains an acylation type without an approved colour.")
}

wrap_axis_label <- function(x, width = 15L) {
  vapply(x, function(z) paste(strwrap(z, width = width), collapse = "\n"), character(1L))
}

make_main_plot <- function(family = font_family) {
  ggplot(plot_source, aes(cancer_plot, segment_height, fill = mod_plot)) +
    geom_col(width = 0.76, colour = "white", linewidth = 0.18) +
    scale_fill_manual(
      values = project_palette[mod_order], breaks = mod_order,
      drop = FALSE, name = "Acylation type"
    ) +
    scale_x_discrete(labels = function(x) wrap_axis_label(x, width = 15L)) +
    scale_y_continuous(
      breaks = seq(0, 12, by = 2),
      labels = label_number(accuracy = 1),
      expand = expansion(mult = c(0, 0.075))
    ) +
    labs(x = NULL, y = "log2(total differential site count + 1)") +
    guides(fill = guide_legend(
      nrow = 1, byrow = TRUE,
      keywidth = grid::unit(3.8, "mm"),
      keyheight = grid::unit(3.0, "mm"),
      title.position = "left"
    )) +
    theme_classic(base_size = 9.5, base_family = family) +
    theme(
      text = element_text(family = family, colour = "black", lineheight = 0.98),
      axis.title = element_text(family = family, size = 10.2, colour = "black"),
      axis.title.x = element_blank(),
      axis.text.y = element_text(family = family, size = 9.0, colour = "black"),
      axis.text.x = element_text(
        family = family, size = 7.9, colour = "black",
        angle = 50, hjust = 1, vjust = 1
      ),
      axis.line = element_line(linewidth = 0.62, colour = "black"),
      axis.ticks = element_line(linewidth = 0.62, colour = "black"),
      axis.ticks.length = grid::unit(0.75, "mm"),
      legend.position = "inside",
      legend.position.inside = c(0.995, 0.985),
      legend.justification.inside = c(1, 1),
      legend.direction = "horizontal",
      legend.title = element_text(
        family = family, size = 8.5, face = "plain", margin = margin(r = 3)
      ),
      legend.text = element_text(family = family, size = 8.1),
      legend.key = element_blank(),
      legend.spacing.x = grid::unit(1.2, "mm"),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.margin = margin(0.8, 1.0, 0.8, 1.0, unit = "mm"),
      panel.grid = element_blank(),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(4, 1, 2, 4, unit = "mm")
    )
}

make_evidence_flow <- function(family = font_family) {
  ggplot() +
    annotate(
      "label", x = 0.5, y = 0.72,
      label = sprintf("Differential\nproteomics\n%s genes", comma(proteomics_gene_count)),
      family = family, fontface = "bold", size = 2.85, lineheight = 1.02,
      colour = "white", fill = "#AA4643", linewidth = 0,
      label.padding = grid::unit(1.7, "mm"),
      label.r = grid::unit(1.5, "mm")
    ) +
    annotate(
      "segment", x = 0.5, xend = 0.5, y = 0.57, yend = 0.46,
      linewidth = 0.55, colour = "#555555",
      arrow = grid::arrow(length = grid::unit(2.1, "mm"), type = "closed")
    ) +
    annotate(
      "text", x = 0.77, y = 0.515,
      label = "Curated literature\nand enzyme evidence",
      family = family, size = 2.35, lineheight = 1.0,
      hjust = 0, colour = "#555555"
    ) +
    annotate(
      "label", x = 0.5, y = 0.29,
      label = sprintf("Combined\ncatalogue\n%s genes", comma(all_gene_count)),
      family = family, fontface = "bold", size = 2.85, lineheight = 1.02,
      colour = "white", fill = "#4572A7", linewidth = 0,
      label.padding = grid::unit(1.7, "mm"),
      label.r = grid::unit(1.5, "mm")
    ) +
    coord_cartesian(xlim = c(0, 1.85), ylim = c(0.08, 0.91), clip = "off") +
    theme_void(base_family = family) +
    theme(
      text = element_text(family = family),
      plot.margin = margin(10, 5, 12, 2, unit = "mm")
    )
}

make_figure <- function(family = font_family) {
  patchwork::wrap_plots(
    plots = list(make_main_plot(family), make_evidence_flow(family)),
    ncol = 2, widths = c(4.25, 1.15)
  ) &
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

width_mm <- 195
height_mm <- 105
png_path <- file.path(figure_dir, "Figure3A.png")
pdf_path <- file.path(figure_dir, "Figure3A.pdf")

ragg::agg_png(
  png_path, width = width_mm, height = height_mm, units = "mm",
  res = 300, background = "white", scaling = 1
)
print(make_figure(font_family))
dev.off()

grDevices::pdf(
  pdf_path, width = width_mm / 25.4, height = height_mm / 25.4,
  family = font_postscript, onefile = TRUE, useDingbats = FALSE,
  paper = "special", bg = "white"
)
print(make_figure(""))
dev.off()

if (!file.copy(png_path, file.path(main_figure_dir, "Figure3A.png"), overwrite = TRUE)) {
  stop("Failed to synchronize the revised Figure3A.png.")
}
if (!file.copy(pdf_path, file.path(main_figure_dir, "Figure3A.pdf"), overwrite = TRUE)) {
  stop("Failed to synchronize the revised Figure3A.pdf.")
}

fwrite(
  plot_source[, .(
    cancer_group, modification, abbreviation, site_count, total_site_count,
    site_fraction, total_log2_sites_plus1, segment_height, display_order
  )],
  file.path(data_dir, "Figure3-A_teacher_revision_source.tsv"),
  sep = "\t", na = "NA"
)
fwrite(
  rbindlist(list(
    data.table(metric = "cancer_group_site_associations", value = sum(cancer_totals$total_site_count)),
    data.table(metric = "proteomics_sites", value = uniqueN(proteomics_sites$site_key)),
    data.table(metric = "proteomics_genes", value = proteomics_gene_count),
    data.table(metric = "combined_genes", value = all_gene_count),
    data.table(metric = "additional_genes_from_curated_cancer_evidence", value = additional_gene_count),
    data.table(metric = "cancer_groups", value = uniqueN(proteomics_sites$cancer_group)),
    data.table(metric = "proteomics_acylation_types", value = uniqueN(proteomics_sites$abbreviation))
  )),
  file.path(data_dir, "Figure3-A_teacher_revision_validation.tsv"),
  sep = "\t", na = "NA"
)

message(
  "Rendered the teacher-guided Figure 3A revision as independent PDF and PNG; ",
  "previous Figure 3A versions were preserved."
)
