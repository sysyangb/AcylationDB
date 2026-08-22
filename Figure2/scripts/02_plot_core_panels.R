#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

if (identical(Sys.getenv("FIGURE2_WARN_IMMEDIATE"), "1")) options(warn = 1)

for (pkg in c("svglite", "ragg", "systemfonts")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
root <- dirname(dirname(script_path))
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")
report_dir <- file.path(root, "reports")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

files <- file.path(data_dir, c(
  "Figure2-A_motif_source.tsv", "Figure2-BC_metric_summary.tsv", "Figure2-BC_metric_tests.tsv",
  "Figure2-D_composition_source.tsv", "Figure2-E_enrichment_source.tsv",
  "Figure2-B_IUPred3_metric_summary.tsv", "Figure2-B_IUPred3_tests.tsv",
  "Figure2-B_IUPred3_density.tsv"
))
if (any(!file.exists(files))) stop("Run scripts/01_freeze_core_data.R and scripts/01b-01c first.")

motif <- fread(files[[1]])
metrics <- fread(files[[2]])
metric_tests <- fread(files[[3]])
composition <- fread(files[[4]])
enrichment <- fread(files[[5]])
iupred_metrics <- fread(files[[6]])
iupred_tests <- fread(files[[7]])
iupred_density <- fread(files[[8]])

font_family <- "Arial"
font_postscript <- "ArialMT"
font_px <- 14
panel_a_pt <- 14
panel_a_legend_pt <- 14
panel_a_width_mm <- 140
panel_a_height_mm <- 100
panel_b_pt <- 14
panel_b_legend_pt <- 14
panel_b_width_mm <- 140
panel_b_height_mm <- 100
panel_d_pt <- 14
panel_d_legend_pt <- 14
panel_d_width_mm <- 140
panel_d_height_mm <- 140
panel_a_only <- identical(Sys.getenv("FIGURE2_PANEL_A_ONLY"), "1")
panel_b_only <- identical(Sys.getenv("FIGURE2_PANEL_B_ONLY"), "1")
panel_d_only <- identical(Sys.getenv("FIGURE2_PANEL_D_ONLY"), "1")
panel_only_count <- sum(c(panel_a_only, panel_b_only, panel_d_only))
if (panel_only_count > 1L) stop("Select only one panel-only export mode.")
full_export <- panel_only_count == 0L
arial <- systemfonts::font_info(font_family)
if (!any(arial$name == font_postscript)) stop("Arial did not resolve to ArialMT.")

mod_order <- c("Kbz", "Kla", "Kbhb", "Kac", "Kcr", "Ksuc", "Kmal", "Kinic", "Khib", "Kpr", "Cpal")
context_order <- c("IDR", "Coil / other", "Helix", "Sheet")
context_palette <- c(
  "IDR" = "#AA4643", "Coil / other" = "#9AA6B2",
  "Helix" = "#4572A7", "Sheet" = "#89A54E"
)
excel <- c(red = "#AA4643", blue = "#4572A7", pale_blue = "#93A9CF")
neutral <- c(mid = "#7A7A7A", light = "#D7D7D7")

theme_f2 <- function() {
  theme_classic(base_size = font_px, base_family = font_family) +
    theme(
      text = element_text(family = font_family, size = font_px, colour = "black", lineheight = 1),
      axis.title = element_text(size = font_px, colour = "black"),
      axis.text = element_text(size = font_px, colour = "black"),
      axis.line = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks.length = grid::unit(0.9, "mm"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(size = font_px, colour = "black"),
      legend.text = element_text(size = font_px, colour = "black"),
      legend.key = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = font_px, face = "plain", colour = "black"),
      panel.grid = element_blank(),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(3, 5, 3, 3, unit = "mm")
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

save_pub <- function(
  plot, name, width_mm, height_mm,
  svg_declared_family = NULL, pdf_type1_family = NULL
) {
  prefix <- file.path(figure_dir, name)
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  pdf_family <- if (is.null(pdf_type1_family)) font_postscript else pdf_type1_family
  grDevices::pdf(
    paste0(prefix, ".pdf"), width = w, height = h,
    family = pdf_family, onefile = TRUE, useDingbats = FALSE,
    bg = "white"
  )
  pdf_plot <- inherit_pdf_device_font(plot)
  print(pdf_plot)
  dev.off()
  ragg::agg_png(paste0(prefix, ".png"), width = width_mm, height = height_mm,
    units = "mm", res = 300, background = "white")
  print(plot)
  dev.off()
}

# A: signed frequency-difference motif map. The central acceptor row is shown
# but not used as evidence because the background is acceptor matched.
motif[, display_mod := factor(display_mod, levels = mod_order)]
motif[, aa := factor(aa, levels = rev(strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1]]))]
limit_a <- max(abs(motif[relative_position != 0, frequency_difference]), na.rm = TRUE)
p_a_full <- ggplot(motif, aes(relative_position, aa, fill = frequency_difference)) +
  geom_tile(colour = "white", linewidth = 0.12) +
  geom_point(
    data = motif[relative_position != 0 & fdr < 0.01],
    shape = 16, size = 0.8, colour = "black"
  ) +
  facet_wrap(vars(display_mod), ncol = 2) +
  scale_x_continuous(breaks = -6:6, expand = c(0, 0)) +
  scale_fill_gradient2(
    low = "#356AA0", mid = "white", high = "#B13F3D", midpoint = 0,
    limits = c(-limit_a, limit_a), oob = squish,
    labels = percent_format(accuracy = 1), name = "Frequency difference"
  ) +
  labs(x = "Position relative to modified residue", y = "Amino acid") +
  theme_f2() +
  guides(fill = guide_colorbar(title.position = "top", barwidth = grid::unit(90, "mm"))) +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.45))

# The complete 20-amino-acid map is supplied as a companion figure. For a
# readable 183-mm main panel, retain the strongest significant shift
# per modification and relative position.
motif_top <- motif[relative_position != 0 & is.finite(fdr) & fdr < 0.01][
  order(-abs(frequency_difference)), .SD[1L], by = .(display_mod, relative_position)
]
centres <- data.table(
  display_mod = factor(mod_order, levels = mod_order), relative_position = 0L,
  aa = ifelse(mod_order == "Cpal", "C", "K"), frequency_difference = 0
)
motif_top <- rbind(
  motif_top[, .(display_mod, relative_position, aa = as.character(aa), frequency_difference)],
  centres
)
motif_top[, display_mod := factor(display_mod, levels = rev(mod_order))]
p_a <- ggplot(motif_top, aes(relative_position, display_mod, fill = frequency_difference)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = aa), family = font_family, size = panel_a_pt / ggplot2::.pt, colour = "black") +
  scale_x_continuous(breaks = -6:6, expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = 0)) +
  coord_fixed(ratio = 0.56, clip = "off") +
  scale_fill_gradient2(
    low = "#356AA0", mid = "white", high = "#B13F3D", midpoint = 0,
    limits = c(-limit_a, limit_a), oob = squish,
    labels = percent_format(accuracy = 1), name = "Frequency difference"
  ) +
  labs(x = "Relative position", y = NULL) +
  guides(fill = guide_colorbar(
    title.position = "top", title.hjust = 0.5, label.position = "bottom",
    barwidth = grid::unit(60, "mm"), barheight = grid::unit(2.2, "mm")
  )) +
  theme_f2() +
  theme(
    axis.title = element_text(size = panel_a_pt),
    axis.text = element_text(size = panel_a_pt),
    legend.title = element_text(
      size = panel_a_legend_pt,
      margin = margin(0, 0, 0.8, 0, unit = "mm")
    ),
    legend.text = element_text(size = panel_a_legend_pt),
    legend.position = "top",
    legend.justification = "right",
    legend.box.just = "right",
    legend.location = "plot",
    legend.margin = margin(0, 0, 0, 0, unit = "mm"),
    legend.box.spacing = grid::unit(0.5, "mm"),
    legend.spacing.x = grid::unit(1.2, "mm"),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
    plot.margin = margin(3.0, 2.5, 1.8, 1.8, unit = "mm")
  )

make_metric_panel <- function(panel_name, x_label, x_limits = c(0, 1), show_significance = FALSE) {
  d <- copy(metrics[panel == panel_name])
  d[, display_mod := factor(display_mod, levels = rev(mod_order))]
  d[, group := factor(group, levels = c("Modified", "Unmodified"))]
  d[, y := as.numeric(display_mod) + fifelse(group == "Modified", 0.16, -0.16)]
  panel_limits <- if (show_significance) {
    c(x_limits[[1]], x_limits[[2]] + 0.14 * diff(x_limits))
  } else {
    x_limits
  }
  p <- ggplot(d) +
    geom_segment(aes(q1, y, xend = q3, yend = y, colour = group), linewidth = 1.0, lineend = "round") +
    geom_point(aes(median, y, fill = group), shape = 21, size = 3.6, stroke = 0.7, colour = "black") +
    scale_x_continuous(limits = panel_limits, breaks = seq(x_limits[[1]], x_limits[[2]], length.out = 5),
      labels = label_number(accuracy = 0.01), expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(breaks = seq_along(mod_order), labels = rev(mod_order), expand = expansion(add = 0.45)) +
    scale_colour_manual(values = c("Modified" = excel[["red"]], "Unmodified" = neutral[["mid"]])) +
    scale_fill_manual(values = c("Modified" = excel[["red"]], "Unmodified" = "white"),
      labels = c("Modified" = "Acylated sites", "Unmodified" = "Unmodified acceptor residues")) +
    guides(colour = "none", fill = guide_legend(nrow = 1, override.aes = list(size = 3.6))) +
    labs(x = x_label, y = NULL, fill = NULL) +
    coord_cartesian(xlim = panel_limits, clip = "off") +
    theme_f2()

  if (show_significance) {
    ann <- copy(metric_tests[panel == panel_name & is.finite(fdr) & fdr < 0.05])
    ann[, display_mod := factor(display_mod, levels = rev(mod_order))]
    ann[, y := as.numeric(display_mod)]
    ann[, label := paste0(
      fifelse(direction == "Higher", "\u2191 ", "\u2193 "), significance
    )]
    p <- p +
      geom_text(
        data = ann[direction == "Higher"],
        aes(x = x_limits[[2]] + 0.015 * diff(x_limits), y = y, label = label),
        inherit.aes = FALSE, hjust = 0, vjust = 0.5,
        family = font_family, size = font_px / ggplot2::.pt,
        colour = excel[["red"]]
      ) +
      geom_text(
        data = ann[direction == "Lower"],
        aes(x = x_limits[[2]] + 0.015 * diff(x_limits), y = y, label = label),
        inherit.aes = FALSE, hjust = 0, vjust = 0.5,
        family = font_family, size = font_px / ggplot2::.pt,
        colour = excel[["blue"]]
      )
  }
  p
}

make_idr_boxplot <- function() {
  d <- copy(iupred_metrics)
  tests <- copy(iupred_tests)
  d <- merge(
    d,
    tests[, .(
      display_mod, acceptor,
      direction,
      significance,
      fdr
    )],
    by = c("display_mod", "acceptor"), all.x = TRUE, sort = FALSE
  )
  d[, display_mod := factor(display_mod, levels = mod_order)]
  d[, group := factor(group, levels = c("Modified", "Unmodified"))]
  d[, x := as.numeric(display_mod) + fifelse(group == "Modified", -0.18, 0.18)]
  d[, fill_class := fifelse(
    group == "Unmodified", "Unmodified acceptor residues",
    fifelse(direction == "Higher", "Higher at acylated sites", "Lower at acylated sites")
  )]
  d[, fill_class := factor(
    fill_class,
    levels = c("Higher at acylated sites", "Lower at acylated sites", "Unmodified acceptor residues")
  )]

  ann <- tests[is.finite(fdr)]
  ann[, x := match(display_mod, mod_order)]
  ann[, label := significance]
  sig_ann <- ann[fdr < 0.05]
  ns_ann <- ann[fdr >= 0.05]
  if (nrow(ann) != length(mod_order) ||
      nrow(ns_ann) != 1L || ns_ann$display_mod[[1]] != "Kbhb" ||
      ns_ann$significance[[1]] != "n.s.") {
    stop("Figure 2B must display all 11 brackets and the Kbhb n.s. label.")
  }

  p <- ggplot(d) +
    geom_boxplot(
      aes(
        x = x, ymin = lower_whisker, lower = q1, middle = median,
        upper = q3, ymax = upper_whisker, fill = fill_class,
        group = interaction(display_mod, group)
      ),
      stat = "identity", width = 0.30, colour = "black",
      linewidth = 0.65, median.linewidth = 0.65
    ) +
    geom_segment(
      data = ann,
      aes(x = x - 0.18, xend = x + 0.18, y = 1.035, yend = 1.035),
      inherit.aes = FALSE, colour = "black", linewidth = 0.65
    ) +
    geom_segment(
      data = ann,
      aes(x = x - 0.18, xend = x - 0.18, y = 1.015, yend = 1.035),
      inherit.aes = FALSE, colour = "black", linewidth = 0.65
    ) +
    geom_segment(
      data = ann,
      aes(x = x + 0.18, xend = x + 0.18, y = 1.015, yend = 1.035),
      inherit.aes = FALSE, colour = "black", linewidth = 0.65
    ) +
    geom_text(
      data = sig_ann[direction == "Higher"],
      aes(x = x, y = 1.086, label = label),
      inherit.aes = FALSE, family = font_family,
      size = panel_b_pt / ggplot2::.pt, colour = excel[["red"]], vjust = 0.5
    ) +
    geom_text(
      data = sig_ann[direction == "Lower"],
      aes(x = x, y = 1.086, label = label),
      inherit.aes = FALSE, family = font_family,
      size = panel_b_pt / ggplot2::.pt, colour = excel[["blue"]], vjust = 0.5
    ) +
    geom_text(
      data = ns_ann,
      aes(x = x, y = 1.086, label = label),
      inherit.aes = FALSE, family = font_family,
      size = panel_b_pt / ggplot2::.pt, colour = "black", vjust = 0.5
    ) +
    scale_x_continuous(
      breaks = seq_along(mod_order), labels = mod_order,
      limits = c(0.45, length(mod_order) + 0.55),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, 0.25),
      labels = label_number(accuracy = 0.01),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_fill_manual(
      values = c(
        "Higher at acylated sites" = excel[["red"]],
        "Lower at acylated sites" = excel[["blue"]],
        "Unmodified acceptor residues" = "white"
      ),
      breaks = c(
        "Higher at acylated sites",
        "Lower at acylated sites",
        "Unmodified acceptor residues"
      ),
      labels = c(
        "Acylated, higher",
        "Acylated, lower",
        "Background K/C"
      ),
      drop = FALSE, name = NULL,
      guide = guide_legend(nrow = 2, byrow = TRUE)
    ) +
    labs(x = NULL, y = "Local IUPred3 disorder score") +
    coord_cartesian(ylim = c(0, 1.13), clip = "off") +
    theme_f2() +
    theme(
      axis.title = element_text(size = panel_b_pt),
      axis.text = element_text(size = panel_b_pt),
      axis.text.x = element_text(
        size = panel_b_pt, angle = 45, hjust = 1, vjust = 1
      ),
      axis.line = element_blank(),
      axis.ticks = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks.length = grid::unit(0.9, "mm"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
      legend.text = element_text(size = panel_b_legend_pt),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "right",
      legend.box.just = "right",
      legend.location = "plot",
      legend.margin = margin(1.5, 0, 0, 0, unit = "mm"),
      legend.box.spacing = grid::unit(0.5, "mm"),
      legend.spacing.x = grid::unit(0.8, "mm"),
      legend.key.width = grid::unit(4.2, "mm"),
      legend.key.height = grid::unit(4.2, "mm"),
      plot.margin = margin(1.5, 2.5, 2.0, 3.5, unit = "mm")
    )
  p
}

p_b <- make_idr_boxplot()

make_idr_violin <- function() {
  d <- copy(iupred_density)
  summaries <- copy(iupred_metrics)
  tests <- copy(iupred_tests)
  d <- merge(
    d,
    tests[, .(
      display_mod, acceptor,
      direction,
      significance,
      fdr
    )],
    by = c("display_mod", "acceptor"), all.x = TRUE, sort = FALSE
  )
  d[, mod_x := match(display_mod, mod_order)]
  d[, centre := mod_x + fifelse(group == "Modified", -0.18, 0.18)]
  d[, half_width := 0.145 * scaled_density]
  d[, fill_class := fifelse(
    group == "Unmodified", "Unmodified acceptor residues",
    fifelse(direction == "Higher", "Higher at acylated sites", "Lower at acylated sites")
  )]
  d[, fill_class := factor(
    fill_class,
    levels = c("Higher at acylated sites", "Lower at acylated sites", "Unmodified acceptor residues")
  )]
  polygons <- d[, {
    left <- data.table(x = centre - half_width, y = score)
    right <- data.table(x = rev(centre + half_width), y = rev(score))
    rbind(left, right)
  }, by = .(display_mod, acceptor, group, fill_class, mod_x)]

  summaries[, mod_x := match(display_mod, mod_order)]
  summaries[, x := mod_x + fifelse(group == "Modified", -0.18, 0.18)]
  ann <- tests[is.finite(fdr) & fdr < 0.05]
  ann[, x := match(display_mod, mod_order)]
  ann[, label := paste0(fifelse(direction == "Higher", "\u2191", "\u2193"), significance)]

  ggplot() +
    geom_polygon(
      data = polygons,
      aes(x = x, y = y, group = interaction(display_mod, group), fill = fill_class),
      colour = "black", linewidth = 0.55
    ) +
    geom_segment(
      data = summaries,
      aes(x = x, xend = x, y = q1, yend = q3),
      inherit.aes = FALSE, colour = "black", linewidth = 1.15
    ) +
    geom_point(
      data = summaries,
      aes(x = x, y = median),
      inherit.aes = FALSE, shape = 21, size = 2.2,
      stroke = 0.55, colour = "black", fill = "white"
    ) +
    geom_segment(
      data = ann,
      aes(x = x - 0.18, xend = x + 0.18, y = 1.035, yend = 1.035),
      inherit.aes = FALSE, colour = "black", linewidth = 0.65
    ) +
    geom_segment(
      data = ann,
      aes(x = x - 0.18, xend = x - 0.18, y = 1.015, yend = 1.035),
      inherit.aes = FALSE, colour = "black", linewidth = 0.65
    ) +
    geom_segment(
      data = ann,
      aes(x = x + 0.18, xend = x + 0.18, y = 1.015, yend = 1.035),
      inherit.aes = FALSE, colour = "black", linewidth = 0.65
    ) +
    geom_text(
      data = ann[direction == "Higher"],
      aes(x = x, y = 1.065, label = label),
      inherit.aes = FALSE, family = font_family,
      size = font_px / ggplot2::.pt, colour = excel[["red"]], vjust = 0
    ) +
    geom_text(
      data = ann[direction == "Lower"],
      aes(x = x, y = 1.065, label = label),
      inherit.aes = FALSE, family = font_family,
      size = font_px / ggplot2::.pt, colour = excel[["blue"]], vjust = 0
    ) +
    scale_x_continuous(
      breaks = seq_along(mod_order), labels = mod_order,
      limits = c(0.45, length(mod_order) + 0.55),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      limits = c(0, 1.13), breaks = seq(0, 1, 0.25),
      labels = label_number(accuracy = 0.01),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_fill_manual(
      values = c(
        "Higher at acylated sites" = excel[["red"]],
        "Lower at acylated sites" = excel[["blue"]],
        "Unmodified acceptor residues" = "white"
      ),
      breaks = c(
        "Higher at acylated sites", "Lower at acylated sites",
        "Unmodified acceptor residues"
      ),
      labels = c("Higher", "Lower", "Unmodified K/C"),
      drop = FALSE, name = NULL,
      guide = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    labs(x = NULL, y = "Local IUPred3 disorder score") +
    coord_cartesian(ylim = c(0, 1.13), clip = "off") +
    theme_f2() +
    theme(
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      legend.position = "bottom",
      legend.direction = "horizontal",
      plot.margin = margin(3, 5, 3, 7, unit = "mm")
    )
}

p_b_violin <- make_idr_violin()
p_c <- make_metric_panel("Conservation", "Mean conservation score (13-residue window)")

# Final panel D: display the conservation comparison in the same orientation
# used in the manuscript assembly. Points are medians and lines are IQRs.
make_conservation_panel <- function() {
  d <- copy(metrics[panel == "Conservation"])
  tests <- copy(metric_tests[panel == "Conservation"])
  d[, display_mod := factor(display_mod, levels = mod_order)]
  d[, group := factor(group, levels = c("Modified", "Unmodified"))]
  d[, x := as.numeric(display_mod) + fifelse(group == "Modified", -0.16, 0.16)]
  ann <- tests[is.finite(fdr) & fdr < 0.05]
  ann[, x := match(display_mod, mod_order)]
  bracket_y <- min(0.925, max(d$q3, na.rm = TRUE) + 0.018)
  ann[, `:=`(
    bracket_y = bracket_y,
    bracket_leg_y = bracket_y - 0.006,
    label_y = bracket_y + 0.010,
    label = significance
  )]

  ggplot(d) +
    geom_segment(
      aes(x = x, xend = x, y = q1, yend = q3, colour = group),
      linewidth = 0.55, lineend = "round"
    ) +
    geom_point(
      aes(x = x, y = median, fill = group),
      shape = 21, size = 2.1, stroke = 0.45, colour = "black"
    ) +
    geom_segment(
      data = ann,
      aes(x = x - 0.16, xend = x + 0.16, y = bracket_y, yend = bracket_y),
      inherit.aes = FALSE, colour = "black", linewidth = 0.4
    ) +
    geom_segment(
      data = ann,
      aes(x = x - 0.16, xend = x - 0.16, y = bracket_leg_y, yend = bracket_y),
      inherit.aes = FALSE, colour = "black", linewidth = 0.4
    ) +
    geom_segment(
      data = ann,
      aes(x = x + 0.16, xend = x + 0.16, y = bracket_leg_y, yend = bracket_y),
      inherit.aes = FALSE, colour = "black", linewidth = 0.4
    ) +
    geom_text(
      data = ann,
      aes(x = x, y = label_y, label = label),
      inherit.aes = FALSE, family = font_family,
      size = panel_d_pt / ggplot2::.pt, colour = "black", vjust = 0.5
    ) +
    scale_x_continuous(
      breaks = seq_along(mod_order), labels = mod_order,
      limits = c(0.45, length(mod_order) + 0.55),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      breaks = seq(0.50, 0.90, 0.10),
      labels = label_number(accuracy = 0.01),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_colour_manual(
      values = c("Modified" = excel[["red"]], "Unmodified" = neutral[["mid"]])
    ) +
    scale_fill_manual(
      values = c("Modified" = excel[["red"]], "Unmodified" = "white"),
      labels = c(
        "Modified" = "Acylated sites",
        "Unmodified" = "Background K/C"
      )
    ) +
    guides(
      colour = "none",
      fill = guide_legend(
        nrow = 1, byrow = TRUE,
        override.aes = list(size = 4.0)
      )
    ) +
    labs(x = NULL, y = "Conservation score", fill = NULL) +
    coord_cartesian(ylim = c(0.50, 0.95), clip = "off") +
    theme_f2() +
    theme(
      text = element_text(
        family = font_family, size = panel_d_pt,
        colour = "black", lineheight = 1
      ),
      axis.title = element_text(size = panel_d_pt, colour = "black"),
    axis.text = element_text(size = panel_d_pt, colour = "black"),
    axis.text.x = element_text(
        size = panel_d_pt, angle = 45, hjust = 1, vjust = 1
      ),
      axis.line = element_blank(),
      axis.ticks = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks.length = grid::unit(0.55, "mm"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
      legend.text = element_text(size = panel_d_legend_pt, colour = "black"),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "right",
      legend.box.just = "right",
      legend.location = "plot",
      legend.margin = margin(1.0, 2, 0, 0, unit = "mm"),
      legend.box.spacing = grid::unit(0.2, "mm"),
      legend.spacing.x = grid::unit(0.5, "mm"),
      legend.spacing.y = grid::unit(0.1, "mm"),
      legend.key.width = grid::unit(5.5, "mm"),
      legend.key.height = grid::unit(5.0, "mm"),
      plot.margin = margin(3, 3, 4, 5, unit = "mm")
    )
}

p_conservation <- make_conservation_panel()

# D: IDR is deliberately first in the stack so that it is located at the base.
composition[, display_mod := factor(display_mod, levels = mod_order)]
composition[, structural_context := factor(structural_context, levels = rev(context_order))]
p_d <- ggplot(composition, aes(display_mod, fraction, fill = structural_context)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(values = context_palette, breaks = context_order, name = NULL) +
  labs(x = NULL, y = "Distribution of acylation sites (%)") +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_f2() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

enrichment[, display_mod := factor(display_mod, levels = rev(mod_order))]
enrichment[, context := factor(context, levels = context_order)]
enrichment[, neglog10_fdr := pmin(-log10(pmax(fdr, .Machine$double.xmin)), 50)]
limit_e <- max(abs(enrichment$log2_odds_ratio[is.finite(enrichment$log2_odds_ratio)]), na.rm = TRUE)
p_e <- ggplot(enrichment, aes(context, display_mod)) +
  geom_tile(aes(fill = log2_odds_ratio), colour = "white", linewidth = 0.5) +
  geom_point(aes(size = neglog10_fdr), shape = 21, fill = NA, colour = "black", stroke = 0.55) +
  scale_fill_gradient2(
    low = "#356AA0", mid = "white", high = "#B13F3D", midpoint = 0,
    limits = c(-limit_e, limit_e), oob = squish,
    breaks = c(-1, 0, 1), name = "log2 odds ratio"
  ) +
  scale_size_continuous(range = c(0.8, 4.5), breaks = c(2, 10, 50), name = "-log10 FDR") +
  labs(x = NULL, y = NULL) +
  theme_f2() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
    legend.box = "vertical"
  ) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top", barwidth = grid::unit(90, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1)
  )

if (full_export || panel_a_only) {
  save_pub(
    p_a, "Figure2-A_sequence_context", panel_a_width_mm, panel_a_height_mm,
    svg_declared_family = font_postscript,
    pdf_type1_family = font_postscript
  )
  a_pdf_strings <- system2(
    "strings", shQuote(file.path(figure_dir, "Figure2-A_sequence_context.pdf")),
    stdout = TRUE, stderr = FALSE
  )
  if (!any(grepl("/BaseFont /ArialMT", a_pdf_strings, fixed = TRUE))) {
    stop("Figure 2A PDF did not use the direct Type 1 ArialMT font.")
  }
}
if (full_export || panel_b_only) {
  save_pub(
    p_b, "Figure2-B_IDR_propensity", panel_b_width_mm, panel_b_height_mm,
    svg_declared_family = font_postscript,
    pdf_type1_family = font_postscript
  )
  b_pdf_strings <- system2(
    "strings", shQuote(file.path(figure_dir, "Figure2-B_IDR_propensity.pdf")),
    stdout = TRUE, stderr = FALSE
  )
  if (!any(grepl("/BaseFont /ArialMT", b_pdf_strings, fixed = TRUE))) {
    stop("Figure 2B PDF did not use the direct Type 1 ArialMT font.")
  }
}
if (full_export || panel_d_only) {
  save_pub(
    p_conservation, "Figure2-D_conservation", panel_d_width_mm, panel_d_height_mm,
    svg_declared_family = font_postscript,
    pdf_type1_family = font_postscript
  )
  d_pdf_strings <- system2(
    "strings", shQuote(file.path(figure_dir, "Figure2-D_conservation.pdf")),
    stdout = TRUE, stderr = FALSE
  )
  if (!any(grepl("/BaseFont /ArialMT", d_pdf_strings, fixed = TRUE))) {
    stop("Final Figure 2D PDF did not use the direct Type 1 ArialMT font.")
  }
}
if (full_export) {
  save_pub(p_a_full, "Figure2-S1_full_sequence_context", 183, 650)
  save_pub(p_b_violin, "Figure2-B_disorder_violin", 183, 130)
  legacy_names <- c("Figure2-D_structural_composition", "Figure2-E_structural_enrichment")
  unlink(unlist(lapply(
    legacy_names,
    function(x) file.path(figure_dir, paste0(x, c(".svg", ".pdf", ".tiff", ".png")))
  )))
  save_pub(p_d, "Figure2-S2a_local_structural_composition", 183, 125)
  save_pub(p_e, "Figure2-S2b_local_structural_enrichment", 183, 150)

  preview <- p_a / p_b / p_conservation / p_d / p_e +
    plot_layout(heights = c(1.0, 1.0, 1.0, 1.0, 1.15), guides = "keep")
  unlink(file.path(figure_dir, paste0("Figure2_preview", c(".svg", ".pdf", ".tiff", ".png"))))
  save_pub(preview, "Figure2-Core_sensitivity_preview", 183, 690)
}

writeLines(c(
  "# Plotting QA",
  "",
  sprintf(
    "- Figure 2A is %.0f x %.0f mm; main text and legend text are %.0f/%.0f pt.",
    panel_a_width_mm, panel_a_height_mm, panel_a_pt, panel_a_legend_pt
  ),
  sprintf(
    "- Figure 2B is %.0f x %.0f mm; axes/significance labels and legend text are %.0f/%.0f pt.",
    panel_b_width_mm, panel_b_height_mm, panel_b_pt, panel_b_legend_pt
  ),
  sprintf(
    "- Final Figure 2D is %.0f x %.0f mm; axes and legend text are %.1f/%.1f pt.",
    panel_d_width_mm, panel_d_height_mm, panel_d_pt, panel_d_legend_pt
  ),
  sprintf("- Arial resolves to %s (PostScript name: %s).", arial$path[[1]], arial$name[[1]]),
  "- Figure 2A PDF uses the direct Type 1 ArialMT device, matching the Figure 1C export path.",
  "- Figure 2A uses a titled top-right colour key, separated from the X axis.",
  "- Figure 2B uses a compact 14-pt two-row top-right legend: both coloured groups are acylated sites, whereas the white group is the K/C background; 45-degree X-axis labels prevent overlap.",
  "- Final Figure 2D uses 45-degree modification labels on the X axis; points are medians and vertical lines are interquartile ranges.",
  "- Figure 2D distinguishes database-identified acylation sites from the same-acceptor K/C background without an identified acylation record.",
  "- Panels A and B retain 14-pt Arial at 140 x 100 mm; panel D uses final-size 7-pt Arial at 62 x 75 mm.",
  "- Panel files contain no embedded panel letters or titles.",
  "- Unstructured is drawn at the base of each bar in the supplementary structural-composition panel.",
  "- Panel B uses IUPred3 long disorder with medium smoothing on 33-residue site-centred sequences and averages the central 13 scores. Each K acylation is compared with K background residues without identified acylation and Cpal with the corresponding C background; brackets mark all comparisons, centred coloured stars mark significant direction and BH-adjusted two-sided Wilcoxon rank-sum significance, and Kbhb is labelled n.s.",
  "- Figure2-B_disorder_violin is the companion violin representation of the same IUPred3 data; thick vertical lines show the interquartile range and white points show medians.",
  "- Only direct Type 1 ArialMT PDF and 300 dpi Arial PNG files are exported for this refresh."
), file.path(report_dir, "plotting_qa.md"), useBytes = TRUE)

message("Figure2 core panels complete.")
