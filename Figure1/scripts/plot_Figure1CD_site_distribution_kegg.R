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

requested_panels <- toupper(Sys.getenv("FIGURE1_CD_PANELS", "CD"))
if (!requested_panels %in% c("C", "D", "CD", "DC")) {
  stop("FIGURE1_CD_PANELS must be C, D, CD or DC.")
}
export_c <- grepl("C", requested_panels, fixed = TRUE)
export_d <- grepl("D", requested_panels, fixed = TRUE)

required_packages <- c("ragg", "systemfonts")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

font_family <- "Arial"
font_postscript <- "ArialMT"
if (!any(systemfonts::font_info(font_family)$name == font_postscript)) {
  stop("Arial did not resolve to the required ArialMT PostScript font.")
}

protein_path <- file.path(data_dir, "Figure1-C_reference_proteome_site_counts.tsv")
top_path <- file.path(data_dir, "Figure1-D_top30pct_KEGG_top10.tsv")
top10 <- fread(top_path, encoding = "UTF-8")
per_protein <- fread(protein_path, encoding = "UTF-8")

required_kegg <- c("description", "Count", "RichFactor", "p_adjust", "neg_log10_fdr")
required_protein <- c("UniProtID", "GeneSymbol", "UniqueAcylationSites", "SiteCountBand")
if (length(setdiff(required_kegg, names(top10)))) {
  stop("Figure 1D source is missing required KEGG columns.")
}
if (length(setdiff(required_protein, names(per_protein)))) {
  stop("Figure 1C source is missing required protein columns.")
}
if (nrow(top10) != 10L || anyNA(top10$neg_log10_fdr) || any(top10$p_adjust <= 0)) {
  stop("Figure 1D must contain exactly 10 valid KEGG pathways.")
}
if (anyNA(per_protein$UniqueAcylationSites) || any(per_protein$UniqueAcylationSites < 0)) {
  stop("Figure 1C contains invalid site counts.")
}

setorder(top10, -neg_log10_fdr, p_adjust, -Count, -RichFactor)
wrapped_pathway_labels <- c(
  "Amyotrophic lateral sclerosis" = "Amyotrophic lateral\nsclerosis",
  "Glycolysis / Gluconeogenesis" = "Glycolysis /\nGluconeogenesis",
  "Systemic lupus erythematosus" = "Systemic lupus\nerythematosus"
)
top10[, description_display := fifelse(
  description %in% names(wrapped_pathway_labels),
  unname(wrapped_pathway_labels[description]),
  description
)]
top10[, description_plot := factor(description_display, levels = rev(description_display))]

pie_levels <- c("0", "1-5", "6-10", "11-20", "21-30", "31-50", "51-100", ">100")
per_protein[, SiteCountBand := cut(
  UniqueAcylationSites,
  breaks = c(-Inf, 0, 5, 10, 20, 30, 50, 100, Inf),
  labels = pie_levels,
  right = TRUE
)]
pie_data <- per_protein[, .(ProteinCount = .N), by = SiteCountBand]
pie_data <- merge(
  data.table(SiteCountBand = factor(pie_levels, levels = pie_levels)),
  pie_data,
  by = "SiteCountBand",
  all.x = TRUE,
  sort = FALSE
)
pie_data[is.na(ProteinCount), ProteinCount := 0L]
pie_data[, Percentage := ProteinCount / sum(ProteinCount) * 100]
pie_data[, `:=`(
  legend_label = sprintf("%s  (%.1f%%)", as.character(SiteCountBand), Percentage),
  slice_label = fifelse(Percentage >= 4, sprintf("%.1f%%", Percentage), ""),
  label_colour = "black"
)]
if (sum(pie_data$ProteinCount) != nrow(per_protein)) {
  stop("Protein records were lost during Figure 1C binning.")
}

if (export_c) {
  fwrite(
    pie_data[, .(SiteCountBand, ProteinCount, Percentage)],
    file.path(data_dir, "Figure1-C_site_count_bins.tsv"),
    sep = "\t", quote = FALSE
  )
  fwrite(
    per_protein[UniqueAcylationSites == 0L],
    file.path(data_dir, "Figure1-C_zero_site_proteins.tsv"),
    sep = "\t", quote = FALSE
  )
}

excel_red <- "#AA4643"
dark_red <- "#75312F"

p_d <- ggplot(top10, aes(neg_log10_fdr, description_plot)) +
  geom_point(
    aes(size = Count, fill = RichFactor),
    shape = 21, colour = dark_red, stroke = 0.32, alpha = 0.97
  ) +
  scale_size_continuous(
    range = c(1.6, 3.6),
    breaks = c(100, 150, 200)
  ) +
  scale_fill_gradient(low = "#F2DEDD", high = excel_red) +
  scale_x_continuous(
    labels = label_number(accuracy = 1),
    expand = expansion(mult = c(0.025, 0.10))
  ) +
  guides(
    size = guide_legend(
      title = "Gene count", order = 1, ncol = 1, title.position = "top",
      override.aes = list(fill = excel_red, colour = dark_red, alpha = 0.97)
    ),
    fill = guide_colourbar(
      title = "Enrichment score", order = 2, direction = "vertical",
      title.position = "top",
      barheight = grid::unit(18, "mm"),
      barwidth = grid::unit(3.2, "mm")
    )
  ) +
  labs(x = "-log10(BH FDR)", y = NULL) +
  theme_classic(base_size = 8.5, base_family = font_family) +
  theme(
    text = element_text(family = font_family, size = 8.5, colour = "black", lineheight = 1),
    axis.title.x = element_text(size = 9, margin = margin(t = 1.2, unit = "mm")),
    axis.text.x = element_text(size = 8.2, colour = "black"),
    axis.text.y = element_text(size = 8.1, colour = "black", margin = margin(r = 0.6, unit = "mm")),
    axis.line = element_line(linewidth = 0.55, colour = "black"),
    axis.ticks = element_line(linewidth = 0.55, colour = "black"),
    axis.ticks.y = element_line(linewidth = 0.55, colour = "black"),
    axis.ticks.length = grid::unit(0.7, "mm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.985, 0.025),
    legend.justification = c(1, 0),
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.title = element_text(size = 7.6, face = "bold", colour = "black"),
    legend.text = element_text(size = 7.2, colour = "black"),
    legend.key.height = grid::unit(3.5, "mm"),
    legend.key.width = grid::unit(3.5, "mm"),
    legend.spacing.y = grid::unit(0.5, "mm"),
    legend.box.spacing = grid::unit(1.0, "mm"),
    legend.margin = margin(0, 0, 0, 0, unit = "mm"),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    plot.margin = margin(2.5, 2.0, 2.2, 2.0, unit = "mm")
  )

pie_colours <- c(
  "0" = "#F2F2F2",
  "1-5" = "#F4E4E3",
  "6-10" = "#E9C7C5",
  "11-20" = "#DBA19E",
  "21-30" = "#CC7C78",
  "31-50" = "#BA5B57",
  "51-100" = excel_red,
  ">100" = "#7A302E"
)
pie_labels <- setNames(pie_data$legend_label, as.character(pie_data$SiteCountBand))

p_c <- ggplot(pie_data, aes(x = "", y = ProteinCount, fill = SiteCountBand)) +
  geom_col(width = 1, colour = "white", linewidth = 0.45) +
  geom_text(
    aes(label = slice_label, colour = label_colour),
    position = position_stack(vjust = 0.5),
    size = 9.4 / ggplot2::.pt,
    family = font_family,
    fontface = "bold",
    show.legend = FALSE
  ) +
  coord_polar(theta = "y", start = -pi / 2, clip = "off") +
  scale_fill_manual(
    values = pie_colours,
    breaks = pie_levels,
    labels = pie_labels,
    drop = FALSE
  ) +
  scale_colour_identity() +
  guides(
    fill = guide_legend(
      title = "Unique sites per protein",
      title.position = "top",
      ncol = 3,
      byrow = TRUE,
      override.aes = list(colour = "white", linewidth = 0.4)
    )
  ) +
  theme_void(base_size = 7.5, base_family = font_family) +
  theme(
    text = element_text(family = font_family, size = 7.5, colour = "black", lineheight = 1),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.box = "vertical",
    legend.box.just = "center",
    legend.title = element_text(size = 9.0, face = "bold", colour = "black"),
    legend.text = element_text(size = 8.2, colour = "black"),
    legend.key.height = grid::unit(3.1, "mm"),
    legend.key.width = grid::unit(3.1, "mm"),
    legend.spacing.y = grid::unit(0, "mm"),
    legend.box.spacing = grid::unit(-3.0, "mm"),
    legend.margin = margin(0, 0, 0, 0, unit = "mm"),
    plot.margin = margin(2.3, 1.5, 2.3, 1.5, unit = "mm")
  )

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

export_pdf_png <- function(plot, output_base, width_mm, height_mm) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  pdf_path <- paste0(output_base, ".pdf")

  grDevices::pdf(
    pdf_path,
    width = width_in,
    height = height_in,
    family = font_postscript,
    onefile = TRUE,
    useDingbats = FALSE,
    bg = "white"
  )
  print(inherit_pdf_device_font(plot))
  dev.off()

  ragg::agg_png(
    paste0(output_base, ".png"),
    width = width_mm,
    height = height_mm,
    units = "mm",
    res = 300,
    background = "white"
  )
  print(plot)
  dev.off()

  pdf_strings <- system2("strings", shQuote(pdf_path), stdout = TRUE, stderr = FALSE)
  pdf_font_ok <-
    any(grepl("/FontName /ArialMT", pdf_strings, fixed = TRUE)) &&
    any(grepl("/BaseFont /ArialMT", pdf_strings, fixed = TRUE)) &&
    any(grepl("/Subtype /Type1", pdf_strings, fixed = TRUE)) &&
    !any(grepl("[A-Z]{6}\\+ArialMT", pdf_strings))
  if (!pdf_font_ok) stop("Direct, non-subset Type 1 ArialMT was not confirmed: ", pdf_path)
}

# B-D are intended for a single horizontal row. Their shared 85-mm height
# preserves the approved source aspect ratios while placing the descriptive
# site-count distribution (C) before the functional KEGG analysis (D).
if (export_c) {
  export_pdf_png(
    p_c,
    file.path(figure_dir, "Figure1-C_protein_site_count_distribution"),
    width_mm = 74,
    height_mm = 85
  )
}
if (export_d) {
  export_pdf_png(
    p_d,
    file.path(figure_dir, "Figure1-D_top30pct_KEGG_top10"),
    width_mm = 85,
    height_mm = 85
  )
}

message("Created requested Figure 1 panel PDF/PNG outputs in: ", figure_dir)
