#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

for (pkg in c("ragg", "systemfonts")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
root <- dirname(dirname(script_path))
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

e_file <- file.path(data_dir, "Figure2-E_modification_interplay_source.tsv")
if (!file.exists(e_file)) stop("Missing source data: ", e_file)

interplay <- fread(e_file)

font_family <- "Arial"
font_postscript <- "ArialMT"
font_pt <- 14
legend_title_pt <- 14
legend_text_pt <- 14
cell_text_pt <- 14
panel_width_mm <- 145
panel_height_mm <- 140
if (!any(systemfonts::font_info(font_family)$name == font_postscript)) {
  stop("Arial did not resolve to ArialMT.")
}

mod_levels <- c("Kbz", "Kla", "Kbhb", "Kac", "Kcr", "Ksuc", "Kmal", "Kinic", "Khib", "Kpr")
x_levels <- head(mod_levels, -1L)
y_levels <- rev(tail(mod_levels, -1L))
effect_palette <- c(low = "#356AA0", mid = "white", high = "#B13F3D")

theme_f2 <- function() {
  theme_classic(base_size = font_pt, base_family = font_family) +
    theme(
      text = element_text(family = font_family, size = font_pt, colour = "black", lineheight = 1),
      axis.title = element_text(size = font_pt, colour = "black"),
      axis.text = element_text(size = font_pt, colour = "black"),
      axis.line = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks.length = grid::unit(0.55, "mm"),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.title = element_text(size = font_pt, colour = "black"),
      legend.text = element_text(size = font_pt, colour = "black"),
      legend.key = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(1.2, 1.5, 1.5, 1.5, unit = "mm")
    )
}

inherit_pdf_device_font <- function(plot) {
  pdf_plot <- plot + theme(text = element_text(family = ""))
  for (i in seq_along(pdf_plot$layers)) {
    if ("family" %in% names(pdf_plot$layers[[i]]$aes_params)) {
      pdf_plot$layers[[i]]$aes_params$family <- ""
    }
  }
  pdf_plot
}

save_pub <- function(plot, name, output_dir) {
  prefix <- file.path(output_dir, name)
  grDevices::pdf(
    paste0(prefix, ".pdf"), width = panel_width_mm / 25.4, height = panel_height_mm / 25.4,
    family = font_postscript, onefile = TRUE, useDingbats = FALSE, bg = "white"
  )
  print(inherit_pdf_device_font(plot))
  dev.off()
  ragg::agg_png(
    paste0(prefix, ".png"), width = panel_width_mm, height = panel_height_mm,
    units = "mm", res = 300, background = "white"
  )
  print(plot)
  dev.off()
}

compact_count <- function(x) {
  fifelse(
    x >= 10000, sprintf("%.0fk", x / 1000),
    fifelse(x >= 1000, sprintf("%.1fk", x / 1000), format(x, big.mark = ",", scientific = FALSE))
  )
}

# E: the lower triangle shows within-protein reuse of the exact same lysine.
# Kbz has no cells on the y axis and Kpr has no cells on the x axis, so these
# empty edge categories are omitted and the panel border encloses only data.
e_plot <- copy(interplay)
e_plot[, `:=`(
  x_mod = factor(mod_a, levels = x_levels),
  y_mod = factor(mod_b, levels = y_levels),
  shared_label = compact_count(shared_sites)
)]
if (nrow(e_plot) != 45L || anyNA(e_plot$x_mod) || anyNA(e_plot$y_mod)) {
  stop("The Figure 2E triangular matrix must contain all 45 pairwise comparisons.")
}
if (!setequal(unique(e_plot$mod_a), x_levels) ||
    !setequal(unique(e_plot$mod_b), rev(y_levels))) {
  stop("Figure 2E axis categories do not match the nonempty triangular matrix edges.")
}
e_limit <- max(abs(e_plot$log2_common_odds_ratio), na.rm = TRUE)
p_e <- ggplot(e_plot, aes(x_mod, y_mod)) +
  geom_tile(aes(fill = log2_common_odds_ratio), colour = "white", linewidth = 0.3) +
  geom_text(
    aes(label = shared_label), family = font_family,
    size = cell_text_pt / ggplot2::.pt, colour = "black"
  ) +
  scale_fill_gradient2(
    low = effect_palette[["low"]], mid = effect_palette[["mid"]], high = effect_palette[["high"]],
    midpoint = 0, limits = c(-e_limit, e_limit), oob = squish,
    breaks = c(-e_limit, 0, e_limit),
    labels = c(
      sprintf("-%.1f\nDepleted", e_limit),
      "0\nNull",
      sprintf("%.1f\nEnriched", e_limit)
    ),
    name = "log2(common OR)"
  ) +
  scale_x_discrete(drop = FALSE, expand = expansion(add = 0)) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = 0)) +
  coord_fixed(ratio = 0.78, clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_f2() +
  theme(
    axis.text.x = element_text(size = font_pt, angle = 45, hjust = 1, vjust = 1),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
    legend.title = element_text(
      size = legend_title_pt, colour = "black",
      margin = margin(0, 6, 0, 0, unit = "mm")
    ),
    legend.text = element_text(size = legend_text_pt, colour = "black"),
    legend.justification = "right",
    legend.box.just = "right",
    legend.location = "plot",
    legend.margin = margin(1.0, 8, 0, 0, unit = "mm"),
    plot.margin = margin(3, 3, 4, 5, unit = "mm")
  ) +
  guides(fill = guide_colorbar(
    title.position = "left", title.hjust = 1, title.vjust = 0.5,
    label.position = "bottom",
    barwidth = grid::unit(45, "mm"), barheight = grid::unit(3.5, "mm")
  ))

save_pub(p_e, "Figure2-E_modification_interplay", figure_dir)

name <- "Figure2-E_modification_interplay"
pdf_path <- file.path(figure_dir, paste0(name, ".pdf"))
pdf_strings <- system2("strings", shQuote(pdf_path), stdout = TRUE, stderr = FALSE)
if (!any(grepl("/BaseFont /ArialMT", pdf_strings, fixed = TRUE))) {
  stop(name, " PDF did not use direct Type 1 ArialMT.")
}
if (any(grepl("[A-Z]{6}\\+ArialMT", pdf_strings))) {
  stop(name, " PDF contains a subset-prefixed ArialMT font.")
}

message("Exported the formal Figure 2E PDF and PNG panel.")
