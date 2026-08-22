#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

required_packages <- c(
  "data.table", "ggplot2", "patchwork", "scales",
  "ragg", "systemfonts"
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
figure_dir <- file.path(project_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Approved Figure 1/2 typography and export path.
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

save_panel <- function(make_plot, stem, width_mm, height_mm) {
  png_path <- file.path(figure_dir, paste0(stem, ".png"))
  pdf_path <- file.path(figure_dir, paste0(stem, ".pdf"))
  ragg::agg_png(
    png_path, width = width_mm, height = height_mm, units = "mm",
    res = 300, background = "white", scaling = 1
  )
  print(make_plot(font_family))
  dev.off()
  grDevices::pdf(
    pdf_path, width = width_mm / 25.4, height = height_mm / 25.4,
    family = font_postscript, onefile = TRUE, useDingbats = FALSE,
    paper = "special", bg = "white"
  )
  print(make_plot(""))
  dev.off()
  invisible(c(pdf_path, png_path))
}

save_base_panel <- function(draw_plot, stem, width_mm, height_mm) {
  png_path <- file.path(figure_dir, paste0(stem, ".png"))
  pdf_path <- file.path(figure_dir, paste0(stem, ".pdf"))
  ragg::agg_png(
    png_path, width = width_mm, height = height_mm, units = "mm",
    res = 300, background = "white", scaling = 1
  )
  draw_plot(font_family, width_mm, height_mm)
  dev.off()
  grDevices::pdf(
    pdf_path, width = width_mm / 25.4, height = height_mm / 25.4,
    family = font_postscript, onefile = TRUE, useDingbats = FALSE,
    paper = "special", bg = "white", pointsize = 10
  )
  draw_plot("", width_mm, height_mm)
  dev.off()
  invisible(c(pdf_path, png_path))
}

read_source <- function(name) {
  path <- file.path(data_dir, name)
  if (!file.exists(path)) stop("Missing plotting source: ", path)
  fread(path, encoding = "UTF-8")
}

# -----------------------------------------------------------------------------
# Figure 3A: original log2(count + 1) stacked bar style.
# -----------------------------------------------------------------------------

a_counts <- read_source("Figure3-A_counts_source.tsv")
required_a <- c(
  "cancer_group", "modification", "abbreviation", "unique_sites",
  "log2_sites_plus1"
)
if (!all(required_a %in% names(a_counts)) || anyDuplicated(
  a_counts[, .(cancer_group, abbreviation)]
)) stop("Figure 3A source contract failed.")
if (any(abs(a_counts$log2_sites_plus1 - log2(a_counts$unique_sites + 1)) > 1e-12)) {
  stop("Figure 3A log2(count + 1) values are inconsistent.")
}
a_cancer_order <- a_counts[, .(raw_total = sum(unique_sites)), by = cancer_group][
  order(-raw_total, cancer_group), cancer_group
]
a_mod_order <- a_counts[, .(raw_total = sum(unique_sites)), by = abbreviation][
  order(-raw_total, abbreviation), abbreviation
]
a_counts[, `:=`(
  cancer_plot = factor(cancer_group, levels = a_cancer_order),
  mod_plot = factor(abbreviation, levels = a_mod_order)
)]

project_palette <- c(
  Kac = "#4E79A7", Khib = "#76B7B2", Kla = "#8B78B8",
  Kcr = "#E39A54", Ksucc = "#D96C75", Kmal = "#72A66A",
  Kbhb = "#B6992D", Cpal = "#5E88B9", Kmyr = "#F28E2B",
  Kpr = "#9C755F", Kbu = "#EDC948", Kglu = "#A0CBE8",
  Koct = "#FFBE7D", Cole = "#B07AA1", Cst = "#FF9DA7",
  Kacac = "#86BCB6", Kmmal = "#BAB0AC", Kinic = "#59A14F"
)
if (!all(a_mod_order %in% names(project_palette))) {
  stop("Figure 3A contains an acylation type without an approved colour.")
}
wrap_axis_label <- function(x, width = 15L) {
  vapply(x, function(z) paste(strwrap(z, width = width), collapse = "\n"), character(1L))
}

make_a <- function(family = font_family) {
  ggplot(a_counts, aes(cancer_plot, log2_sites_plus1, fill = mod_plot)) +
    geom_col(width = 0.82, colour = "white", linewidth = 0.13) +
    scale_fill_manual(
      values = project_palette[a_mod_order], breaks = a_mod_order,
      drop = FALSE, name = "Acylation type"
    ) +
    scale_x_discrete(labels = function(x) wrap_axis_label(x, width = 15L)) +
    scale_y_continuous(
      labels = label_number(accuracy = 1),
      expand = expansion(mult = c(0, 0.045))
    ) +
    labs(
      x = NULL,
      y = "Sum across acylation types of\nlog2(site count + 1)"
    ) +
    guides(fill = guide_legend(
      nrow = 2, byrow = TRUE,
      keywidth = grid::unit(4.0, "mm"),
      keyheight = grid::unit(3.2, "mm"),
      title.position = "left"
    )) +
    theme_classic(base_size = 9.5, base_family = family) +
    theme(
      text = element_text(family = family, colour = "black", lineheight = 0.98),
      axis.title = element_text(family = family, size = 10.5, colour = "black"),
      axis.title.x = element_blank(),
      axis.text.y = element_text(family = family, size = 8.8, colour = "black"),
      axis.text.x = element_text(
        family = family, size = 7.3, colour = "black",
        angle = 58, hjust = 1, vjust = 1
      ),
      axis.line = element_line(linewidth = 0.65, colour = "black"),
      axis.ticks = element_line(linewidth = 0.65, colour = "black"),
      axis.ticks.length = grid::unit(0.8, "mm"),
      legend.position = "inside",
      legend.position.inside = c(0.992, 0.985),
      legend.justification.inside = c(1, 1),
      legend.direction = "horizontal",
      legend.title = element_text(
        family = family, size = 8.6, face = "plain", margin = margin(r = 4)
      ),
      legend.text = element_text(family = family, size = 8.2),
      legend.key = element_blank(),
      legend.spacing.x = grid::unit(1.3, "mm"),
      legend.box.spacing = grid::unit(0, "mm"),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.box.background = element_blank(),
      legend.margin = margin(1.0, 1.2, 1.0, 1.2, unit = "mm"),
      panel.grid = element_blank(),
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(4, 6, 2, 4, unit = "mm")
    )
}

# -----------------------------------------------------------------------------
# Figure 3B: original ten-class pie style.
# -----------------------------------------------------------------------------

b_source <- read_source("Figure3-B_functional_group_source.tsv")
b_map <- c(
  "RNA-binding proteins" = "RBP",
  "Transcription factors" = "TF",
  "E3 ubiquitin ligases" = "E3",
  "Other enzymes" = "Enzyme",
  "Receptors and cell-adhesion proteins" = "Receptors / adhesion",
  "Transporters and channels" = "Transporters / channels",
  "Cytoskeletal and motor proteins" = "Cytoskeletal / motor",
  "Secreted and extracellular-matrix proteins" = "Secreted / ECM",
  "Molecular chaperones" = "Chaperones",
  "Other proteins" = "Other"
)
class_order <- unname(b_map)
if (
  nrow(b_source) != 10L || !setequal(b_source$functional_group, names(b_map)) ||
    sum(b_source$genes_n) != 4551L || abs(sum(b_source$proportion) - 1) > 1e-10
) stop("Figure 3B mutually exclusive 4,551-gene contract failed.")
b_source[, class := unname(b_map[functional_group])]
setorder(b_source, display_order)
if (!identical(b_source$class, class_order)) stop("Figure 3B class order changed.")
b_source[, original_display_order := display_order]
setorder(b_source, -proportion, original_display_order)
b_slice_order <- b_source$class
if (any(diff(b_source$proportion) > 0)) {
  stop("Figure 3B pie slices are not ordered by descending proportion.")
}
b_legend_order <- c(b_slice_order[b_slice_order != "Other"], "Other")
if (tail(b_legend_order, 1L) != "Other") {
  stop("Figure 3B legend must place Other last.")
}
b_source[, ymax := cumsum(genes_n)]
b_source[, ymin := shift(ymax, fill = 0)]
b_source[, ymid := (ymin + ymax) / 2]
b_source[, `:=`(
  label_inside = proportion >= 0.025,
  label_radial = proportion < 0.07,
  label_radius_fraction = fcase(
    proportion >= 0.10, 0.56,
    proportion >= 0.05, 0.68,
    default = 0.76
  )
)]

excel <- c(
  red = "#AA4643", blue = "#4572A7", green = "#89A54E",
  purple = "#71588F", orange = "#DB843D", teal = "#3D96AE",
  brown = "#A47D7C", light_blue = "#92A8CD",
  light_green = "#B5CA92", pink = "#CC79A7", grey = "#7A7A7A"
)
class_colours <- c(
  RBP = excel[["red"]], TF = excel[["blue"]], E3 = excel[["green"]],
  Enzyme = excel[["purple"]], `Receptors / adhesion` = excel[["orange"]],
  `Transporters / channels` = excel[["teal"]],
  `Cytoskeletal / motor` = excel[["brown"]],
  `Secreted / ECM` = excel[["light_blue"]],
  Chaperones = excel[["light_green"]], Other = excel[["pink"]]
)
legend_names <- c(
  RBP = "RBPs", TF = "TFs", E3 = "E3s", Enzyme = "Enzymes",
  `Receptors / adhesion` = "Receptors/adhesion",
  `Transporters / channels` = "Transporters/channels",
  `Cytoskeletal / motor` = "Cytoskeletal/motor",
  `Secreted / ECM` = "Secreted/ECM", Chaperones = "Chaperones",
  Other = "Other"
)
legend_labels <- paste0(
  legend_names[b_legend_order], " ",
  b_source[match(b_legend_order, class), percent_label]
)

b_height_mm <- 52
b_pie_radius_mm <- b_height_mm / 2
b_legend_gap_mm <- 0.5
b_legend_key_mm <- 3.2
b_legend_text_gap_mm <- 1.0

measure_b_legend_text_mm <- function() {
  grDevices::pdf(
    NULL, width = 5, height = 2, family = font_postscript,
    useDingbats = FALSE, pointsize = 10
  )
  on.exit(dev.off(), add = TRUE)
  par(family = "", ps = 10)
  max(strwidth(legend_labels, units = "inches", cex = 1)) * 25.4
}

b_legend_text_width_mm <- measure_b_legend_text_mm()
b_width_mm <-
  2 * b_pie_radius_mm + b_legend_gap_mm + b_legend_key_mm +
  b_legend_text_gap_mm + b_legend_text_width_mm

draw_b <- function(family = font_family, width_mm = b_width_mm, height_mm = b_height_mm) {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(
    mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xaxs = "i", yaxs = "i",
    family = family, ps = 10
  )
  plot.new()
  plot.window(
    xlim = c(0, width_mm), ylim = c(0, height_mm),
    xaxs = "i", yaxs = "i", asp = 1
  )

  fractions <- b_source$genes_n / sum(b_source$genes_n)
  angle_start <- pi / 2 + 2 * pi * c(0, head(cumsum(fractions), -1L))
  angle_end <- pi / 2 + 2 * pi * cumsum(fractions)
  centre_x <- b_pie_radius_mm
  centre_y <- b_pie_radius_mm

  for (i in seq_len(nrow(b_source))) {
    theta <- seq(
      angle_start[[i]], angle_end[[i]],
      length.out = max(12L, ceiling(180 * fractions[[i]]) + 2L)
    )
    polygon(
      c(centre_x, centre_x + b_pie_radius_mm * cos(theta)),
      c(centre_y, centre_y + b_pie_radius_mm * sin(theta)),
      col = unname(class_colours[b_source$class[[i]]]),
      border = "white", lwd = 0.65
    )
    if (b_source$label_inside[[i]]) {
      theta_mid <- (angle_start[[i]] + angle_end[[i]]) / 2
      label_colour <- unname(class_colours[b_source$class[[i]]])
      label_rgb <- grDevices::col2rgb(label_colour) / 255
      label_luminance <- sum(c(0.299, 0.587, 0.114) * label_rgb[, 1L])
      label_rotation <- if (b_source$label_radial[[i]]) {
        (theta_mid * 180 / pi) %% 360
      } else {
        0
      }
      if (label_rotation > 90 && label_rotation <= 270) {
        label_rotation <- label_rotation + 180
      }
      text(
        centre_x + b_source$label_radius_fraction[[i]] * b_pie_radius_mm * cos(theta_mid),
        centre_y + b_source$label_radius_fraction[[i]] * b_pie_radius_mm * sin(theta_mid),
        labels = b_source$percent_label[[i]],
        col = if (label_luminance > 0.62) "black" else "white",
        cex = 1, family = family, srt = label_rotation
      )
    }
  }

  legend_x <- 2 * b_pie_radius_mm + b_legend_gap_mm
  text_x <- legend_x + b_legend_key_mm + b_legend_text_gap_mm
  row_pitch_mm <- 4.0
  legend_y <- centre_y + row_pitch_mm * ((length(b_legend_order) - 1L) / 2)
  for (i in seq_along(b_legend_order)) {
    y <- legend_y - (i - 1L) * row_pitch_mm
    rect(
      legend_x, y - b_legend_key_mm / 2,
      legend_x + b_legend_key_mm, y + b_legend_key_mm / 2,
      col = unname(class_colours[b_legend_order[[i]]]), border = NA
    )
    text(
      text_x, y, labels = legend_labels[[i]], adj = c(0, 0.5),
      cex = 1, family = family, col = "black"
    )
  }
}

# -----------------------------------------------------------------------------
# Figure 3C: somatic-versus-germline exact-site overlap mirror bars.
# The denominator-based display rule includes every modification with at least
# 1,000 total sites; the mutation hit count is not used for selection.
# -----------------------------------------------------------------------------

c_all <- read_source("Figure3-C_somatic_germline_rates_all_modifications.tsv")
c_source <- read_source("Figure3-C_somatic_germline_mirror_source.tsv")
c_eligible <- sort(c_all[total_sites >= 1000L, abbreviation])
if (
  nrow(c_all) != 26L || length(c_eligible) != 11L ||
    !identical(sort(unique(c_source$abbreviation)), c_eligible) ||
    nrow(c_source) != 22L ||
    any(c_all$selected_for_plot != (c_all$total_sites >= 1000L)) ||
    any(c_source[, uniqueN(mutation_type), by = abbreviation]$V1 != 2L)
) stop("Figure 3C >=1,000-total-site display contract failed.")

c_source[, signed_rate_pct := fifelse(
  mutation_type == "Germline disease variant", -rate_pct, rate_pct
)]
c_source[, rate_label := sprintf("%.2f%%", rate_pct)]
c_source[, mutation_type := factor(
  mutation_type,
  levels = c("Germline disease variant", "Somatic cancer mutation")
)]
c_order <- unique(c_source[order(display_order), abbreviation])
c_source[, modification_plot := factor(abbreviation, levels = rev(c_order))]
c_wide <- unique(c_source[, .(
  display_order, modification, abbreviation, modification_plot,
  total_sites, distinct_overlap_sites, both_types_sites
)])
setorder(c_wide, display_order)

global_somatic_rate <- 100 * sum(c_all$somatic_sites) / sum(c_all$total_sites)
global_germline_rate <- 100 * sum(c_all$germline_sites) / sum(c_all$total_sites)
mutation_colours <- c(
  "Germline disease variant" = "#E3A14A",
  "Somatic cancer mutation" = "#4E79A7"
)

make_c <- function(family = font_family) {
  ggplot(c_source, aes(signed_rate_pct, modification_plot, fill = mutation_type)) +
    geom_vline(xintercept = 0, linewidth = 0.55, colour = "black") +
    geom_vline(
      xintercept = c(-global_germline_rate, global_somatic_rate),
      linewidth = 0.38, linetype = 2, colour = "#666666"
    ) +
    geom_col(width = 0.68, colour = "white", linewidth = 0.25) +
    geom_text(
      data = c_source[mutation_type == "Germline disease variant"],
      aes(x = signed_rate_pct - 0.13, label = rate_label),
      hjust = 1, size = 10 / ggplot2::.pt,
      family = family, colour = "#262626"
    ) +
    geom_text(
      data = c_source[mutation_type == "Somatic cancer mutation"],
      aes(x = signed_rate_pct - 0.13, label = rate_label),
      hjust = 1, size = 10 / ggplot2::.pt,
      family = family, colour = "white"
    ) +
    scale_fill_manual(
      values = mutation_colours, breaks = names(mutation_colours), name = NULL
    ) +
    scale_x_continuous(
      limits = c(-5.5, 10.5),
      breaks = c(-4, -2, 0, 2, 4, 6, 8, 10),
      labels = function(x) ifelse(x == 0, "0", paste0(abs(x), "%")),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_discrete(expand = expansion(add = c(0.30, 0.35))) +
    labs(
      x = "<- Germline disease       Somatic cancer ->",
      y = NULL
    ) +
    theme_classic(base_size = 10, base_family = family) +
    theme(
      text = element_text(family = family, size = 10, colour = "black"),
      axis.title.x = element_text(
        family = family, size = 10, margin = margin(t = 1.0, unit = "mm")
      ),
      axis.text.x = element_text(family = family, size = 10, colour = "black"),
      axis.text.y = element_text(
        family = family, size = 10, face = "bold", colour = "black"
      ),
      axis.line.y = element_blank(),
      axis.line.x = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks.y = element_blank(),
      axis.ticks.x = element_line(linewidth = 0.35, colour = "black"),
      panel.grid.major.x = element_line(linewidth = 0.25, colour = "#E6E6E6"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none",
      plot.margin = margin(1.5, 2.0, 2.0, 2.6, unit = "mm")
    )
}

# -----------------------------------------------------------------------------
# Figure 3D: recurrent-site atlas. The screening funnel remains in Source Data
# for auditability but is intentionally omitted from the revised visual.
# -----------------------------------------------------------------------------

d_funnel <- read_source("Figure3-D_funnel_source.tsv")
d_sites <- read_source("Figure3-D_recurrent_site_source.tsv")
if (
  nrow(d_funnel) != 5L || any(diff(d_funnel$unique_sites) > 0) ||
    nrow(d_sites) != 732L || any(d_sites$datasets_n < 2L) ||
    any(d_sites$publications_n < 2L) || any(d_sites$direction_consistency < 0.80) ||
    !setequal(d_sites$abbreviation, c("Kac", "Kla", "Kmal")) ||
    !identical(d_funnel$unique_sites[[5L]], sum(d_sites$exact_curated_support))
) stop("Figure 3D recurrent-site contract failed.")

d_style <- list(
  body = 10, axis_title = 11, axis_text = 10, legend = 10,
  dense = 10, strip = 10, line = 0.55, tick_mm = 0.65
)
d_theme <- function(family = font_family) {
  theme_classic(base_size = d_style$body, base_family = family) +
    theme(
      text = element_text(
        family = family, size = d_style$body, colour = "black", lineheight = 1
      ),
      axis.title = element_text(
        family = family, size = d_style$axis_title, colour = "black"
      ),
      axis.title.x = element_text(margin = margin(t = 1.5, unit = "mm")),
      axis.title.y = element_text(margin = margin(r = 1.5, unit = "mm")),
      axis.text = element_text(
        family = family, size = d_style$axis_text, colour = "black"
      ),
      axis.line = element_line(linewidth = d_style$line, colour = "black"),
      axis.ticks = element_line(linewidth = d_style$line, colour = "black"),
      axis.ticks.length = grid::unit(d_style$tick_mm, "mm"),
      legend.position = "bottom", legend.direction = "horizontal",
      legend.title = element_text(
        family = family, size = d_style$legend, face = "bold", colour = "black"
      ),
      legend.text = element_text(
        family = family, size = d_style$legend, colour = "black"
      ),
      legend.key = element_blank(),
      legend.margin = margin(0, 0, 0, 0, unit = "mm"),
      legend.box.margin = margin(0, 0, 0, 0, unit = "mm"),
      legend.box.spacing = grid::unit(0.8, "mm"),
      panel.grid = element_blank(),
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(3, 5, 3, 3, unit = "mm")
    )
}

make_d <- function(family = font_family) {
  sites <- copy(d_sites)
  setorder(sites, recurrence_rank)
  label_sites <- sites[site_label == "NPM1 K239Kla"]
  label_sites[, `:=`(
    label_y = datasets_n + 0.28,
    label_x = median_log2fc + 0.12
  )]
  x_lim <- range(c(sites$minimum_log2fc, sites$maximum_log2fc), na.rm = TRUE)
  x_lim <- c(min(-0.75, x_lim[[1L]]) - 0.10, max(3.8, x_lim[[2L]]) + 0.90)
  mod_colours <- c(Kac = excel[["red"]], Kla = excel[["blue"]], Kmal = excel[["green"]])
  ggplot(sites, aes(median_log2fc, datasets_n)) +
    geom_vline(xintercept = 0, linewidth = 0.45, colour = "#777777") +
    geom_point(
      aes(size = cancer_groups_n, fill = abbreviation),
      position = position_jitter(width = 0, height = 0.12, seed = 239),
      shape = 21, stroke = 0, alpha = 0.82
    ) +
    geom_text(
      data = label_sites,
      aes(x = label_x, y = label_y, label = site_label),
      inherit.aes = FALSE, hjust = 0, vjust = 0.5,
      family = family, size = d_style$dense / ggplot2::.pt, colour = "black"
    ) +
    geom_point(
      data = sites[site_label == "NPM1 K239Kla"], aes(fill = abbreviation),
      shape = 23, size = 4.7, stroke = 0.85, colour = "black",
      show.legend = FALSE
    ) +
    scale_fill_manual(
      values = mod_colours, breaks = names(mod_colours),
      name = "Modification", drop = FALSE
    ) +
    scale_size_area(
      name = "Cancer groups", breaks = c(1, 3, 6), limits = c(1, 6),
      max_size = 5.2
    ) +
    scale_x_continuous(
      limits = x_lim, breaks = -1:4, expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      limits = c(1.55, 8.55), breaks = 2:8,
      expand = expansion(mult = c(0, 0))
    ) +
    guides(
      fill = guide_legend(
        title.position = "left", nrow = 1, order = 1,
        override.aes = list(shape = 21, size = 4, stroke = 0)
      ),
      size = guide_legend(
        title.position = "left", nrow = 1, order = 2,
        override.aes = list(shape = 21, fill = "#777777", stroke = 0)
      )
    ) +
    labs(
      x = "Median log2 fold change (tumour / normal)",
      y = "Independent datasets"
    ) + d_theme(family) +
    theme(
      legend.position = "top",
      legend.justification = "right",
      legend.box.just = "right",
      legend.location = "plot",
      legend.box = "vertical",
      legend.direction = "horizontal",
      legend.background = element_blank(),
      legend.spacing.x = grid::unit(0.6, "mm"),
      legend.spacing.y = grid::unit(0.15, "mm"),
      legend.key.width = grid::unit(2.5, "mm"),
      legend.key.height = grid::unit(2.4, "mm"),
      plot.margin = margin(2.5, 7, 3, 5, unit = "mm")
    )
}

# -----------------------------------------------------------------------------
# Figure 3E: original 2 x 3 NPM1 K239Kla patient boxplots.
# -----------------------------------------------------------------------------

e_values <- read_source("Figure3-E_patient_values_source.tsv")
if (
  nrow(e_values) != 102L || uniqueN(e_values$dataset_id) != 6L ||
    e_values[group == "Normal", .N] != 51L ||
    e_values[group == "Tumour", .N] != 51L ||
    !setequal(e_values$group, c("Normal", "Tumour")) ||
    any(!is.finite(e_values$abundance)) || any(e_values$log2_tumour_normal <= 0) ||
    any(!is.finite(e_values$fdr) | e_values$fdr <= 0 | e_values$fdr >= 0.05) ||
    any(e_values$pairing_identifier_available)
) stop("Figure 3E patient-value contract failed.")
e_counts <- e_values[, .N, by = .(dataset_id, group)]
e_meta_count <- unique(e_values[, .(dataset_id, normal_samples, tumour_samples)])
if (
  any(merge(
    e_counts[group == "Normal", .(dataset_id, observed = N)],
    e_meta_count[, .(dataset_id, expected = normal_samples)], by = "dataset_id"
  )[, observed != expected]) ||
    any(merge(
      e_counts[group == "Tumour", .(dataset_id, observed = N)],
      e_meta_count[, .(dataset_id, expected = tumour_samples)], by = "dataset_id"
    )[, observed != expected])
) stop("Figure 3E sample counts do not match database metadata.")

e_values[, group := factor(group, levels = c("Normal", "Tumour"))]
e_meta <- unique(e_values[, .(
  dataset_id, cancer_type, pubmed_id, normal_samples, tumour_samples,
  log2_tumour_normal, fdr
)])
e_meta[, facet_label := vapply(
  cancer_type,
  function(value) paste(strwrap(value, width = 24), collapse = "\n"),
  character(1L)
)]
e_ranges <- e_values[, .(data_min = min(abundance), data_max = max(abundance)), by = dataset_id]
e_meta <- merge(e_meta, e_ranges, by = "dataset_id", all.x = TRUE, sort = FALSE)
e_meta[, data_span := pmax(data_max - data_min, abs(data_max) * 0.10, 1e-6)]
e_meta[, `:=`(
  bracket_y = data_max + 0.10 * data_span,
  bracket_tip_y = data_max + 0.10 * data_span - 0.045 * data_span,
  star_y = data_max + 0.10 * data_span + 0.025 * data_span,
  significance_label = fcase(
    fdr < 0.001, "***", fdr < 0.01, "**", fdr < 0.05, "*", default = "ns"
  )
)]
setorder(e_meta, -log2_tumour_normal, fdr, dataset_id)
e_meta[, facet_order := seq_len(.N)]
e_values <- merge(
  e_values, e_meta[, .(dataset_id, facet_label, facet_order)],
  by = "dataset_id", all.x = TRUE, sort = FALSE
)
e_facet_levels <- e_meta[order(facet_order), facet_label]
e_values[, facet_label := factor(facet_label, levels = e_facet_levels)]
e_meta[, facet_label := factor(facet_label, levels = e_facet_levels)]

make_e <- function(family = font_family) {
  ggplot(e_values, aes(group, abundance, fill = group)) +
    geom_boxplot(
      width = 0.48, linewidth = 0.55, outlier.shape = NA, colour = "black"
    ) +
    geom_point(
      aes(colour = group),
      position = position_jitter(width = 0.075, height = 0, seed = 239),
      size = 2.0, alpha = 0.90, stroke = 0
    ) +
    geom_segment(
      data = e_meta, aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
      inherit.aes = FALSE, linewidth = 0.55, colour = "black"
    ) +
    geom_segment(
      data = e_meta, aes(x = 1, xend = 1, y = bracket_tip_y, yend = bracket_y),
      inherit.aes = FALSE, linewidth = 0.55, colour = "black"
    ) +
    geom_segment(
      data = e_meta, aes(x = 2, xend = 2, y = bracket_tip_y, yend = bracket_y),
      inherit.aes = FALSE, linewidth = 0.55, colour = "black"
    ) +
    geom_text(
      data = e_meta, aes(x = 1.5, y = star_y, label = significance_label),
      inherit.aes = FALSE, vjust = 0, family = family,
      size = 12 / ggplot2::.pt, colour = "black"
    ) +
    facet_wrap(
      vars(facet_label), ncol = 3, scales = "free_y",
      axes = "all_x", axis.labels = "margins"
    ) +
    scale_fill_manual(values = c(Normal = "white", Tumour = "#F5E2E1"), guide = "none") +
    scale_colour_manual(
      values = c(Normal = "#777777", Tumour = "#AA4643"), guide = "none"
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.10, 0.08))) +
    labs(x = NULL, y = "Study-specific K239 lactylation abundance") +
    theme_classic(base_size = 12, base_family = family) +
    theme(
      text = element_text(
        family = family, size = 12, colour = "black", lineheight = 1
      ),
      axis.title.x = element_blank(),
      axis.title.y = element_text(
        family = family, size = 14, colour = "black",
        margin = margin(r = 1.8, unit = "mm")
      ),
      axis.text.x = element_text(
        family = family, size = 12, colour = "black",
        margin = margin(t = 0.8, unit = "mm")
      ),
      axis.text.y = element_text(family = family, size = 12, colour = "black"),
      axis.line.x = element_line(linewidth = 0.55, colour = "black"),
      axis.line.y = element_line(linewidth = 0.55, colour = "black"),
      axis.ticks = element_line(linewidth = 0.55, colour = "black"),
      axis.ticks.length = grid::unit(0.60, "mm"),
      strip.background = element_blank(),
      strip.text = element_text(
        family = family, size = 10.5, face = "plain", colour = "black",
        lineheight = 0.94, margin = margin(b = 1.0, unit = "mm")
      ),
      panel.spacing.x = grid::unit(5.0, "mm"),
      panel.spacing.y = grid::unit(5.5, "mm"),
      panel.grid = element_blank(),
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(2.0, 2.2, 1.0, 2.4, unit = "mm")
    )
}

panel_arg <- grep("^--panel=", commandArgs(trailingOnly = TRUE), value = TRUE)
panels_to_render <- if (length(panel_arg)) {
  strsplit(sub("^--panel=", "", panel_arg[[1L]]), "", fixed = TRUE)[[1L]]
} else {
  LETTERS[1:5]
}
if (!length(panels_to_render) || any(!panels_to_render %in% LETTERS[1:5])) {
  stop("--panel must contain one or more letters from A to E.")
}
if ("A" %in% panels_to_render) save_panel(make_a, "Figure3A", 195, 105)
if ("B" %in% panels_to_render) {
  save_base_panel(draw_b, "Figure3B", b_width_mm, b_height_mm)
}
if ("C" %in% panels_to_render) save_panel(make_c, "Figure3C", 120, 105)
if ("D" %in% panels_to_render) save_panel(make_d, "Figure3D", 130, 105)
if ("E" %in% panels_to_render) save_panel(make_e, "Figure3E", 170, 145)

figure_contract <- data.table(
  panel = paste0("Figure3", LETTERS[1:5]),
  width_mm = c(195, b_width_mm, 120, 130, 170),
  height_mm = c(105, 52, 105, 105, 145),
  pdf_device = "grDevices::pdf",
  pdf_family = "ArialMT",
  png_device = "ragg::agg_png",
  composite = FALSE,
  panel_label = FALSE,
  layout = c(
    paste(
      "Stacked bar; legend inside upper right; y-axis explicitly states sum",
      "across acylation types; x-axis title omitted;",
      "no in-panel panel letter"
    ),
    paste(
      "Ten-class pie; slices ordered by descending proportion; eight categories",
      "from 3.0% to 31.1% labelled in-pie; two 1.0% categories omitted in-pie;",
      "one-column legend at right with Other last; all displayed text at least 10 pt;",
      "exact-coordinate base R drawing; 0.5 mm pie-to-legend gap;",
      "content-defined width and 52 mm height; zero outer margin;",
      "no in-panel panel letter"
    ),
    paste(
      "Somatic-germline exact-site mirror bars; width 120 mm; all displayed",
      "text at least 10 pt; no in-panel title, count column, selection note",
      "or panel letter"
    ),
    paste(
      "Recurrent-site atlas only; width 130 mm; legend outside above upper right;",
      "no outline support encoding; only NPM1 K239Kla labelled; black-outlined",
      "NPM1 diamond drawn last; all displayed text at least 10 pt;",
      "no in-panel panel letter"
    ),
    paste(
      "NPM1 K239Kla boxplots; width 170 mm; all displayed text at least",
      "10.5 pt; no in-panel panel letter"
    )
  )
)
fwrite(
  figure_contract, file.path(data_dir, "Figure3-figure_contract.tsv"),
  sep = "\t", na = "NA"
)
message(
  "Rendered independent Figure 3 panel(s) ",
  paste(panels_to_render, collapse = ", "), " as PDF and PNG only."
)
