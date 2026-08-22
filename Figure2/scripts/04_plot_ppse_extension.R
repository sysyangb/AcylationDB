#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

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

required <- file.path(data_dir, c(
  "site_annotations.tsv.gz", "unmodified_acceptor_background.tsv.gz",
  "ppse_acceptor_annotations.tsv.gz"
))
status_file <- file.path(report_dir, "ppse_fetch_status.tsv")
if (any(!file.exists(c(required, status_file)))) stop("Run the core freeze and pPSE stream first.")

sites <- fread(cmd = paste("gzip -dc", shQuote(required[[1]])))
background <- fread(cmd = paste("gzip -dc", shQuote(required[[2]])))
ppse <- fread(cmd = paste("gzip -dc", shQuote(required[[3]])))
status_dt <- fread(status_file)

needed_ppse_columns <- c(
  "uniprot_id", "position", "aa", "plddt", "ppse_12_70_pae",
  "structure_group", "af_version"
)
if (!all(needed_ppse_columns %chin% names(ppse))) {
  stop("The pPSE table predates the StructureMap structural-group extension; rerun script 03.")
}

targets <- unique(c(sites$uniprot_id, background$uniprot_id))
valid_ppse_proteins <- unique(ppse[!is.na(structure_group) & nzchar(structure_group), uniprot_id])
coverage <- length(intersect(targets, valid_ppse_proteins)) / length(targets)
minimum_coverage <- as.numeric(Sys.getenv("FIGURE2_MIN_PPSE_COVERAGE", "0.90"))
if (!is.finite(minimum_coverage) || minimum_coverage <= 0 || minimum_coverage > 1) {
  stop("FIGURE2_MIN_PPSE_COVERAGE must be in (0, 1].")
}
if (!is.finite(coverage) || coverage < minimum_coverage) {
  stop(sprintf(
    "AlphaFold/StructureMap protein coverage is %.2f%%; at least %.2f%% is required for the final panels.",
    100 * coverage, 100 * minimum_coverage
  ))
}

setkey(ppse, uniprot_id, position)
site_af <- merge(sites, ppse, by = c("uniprot_id", "position"), all.x = TRUE, suffixes = c("", "_af"))
bg_af <- merge(background, ppse, by = c("uniprot_id", "position"), all.x = TRUE, suffixes = c("", "_af"))
site_af[, af_valid := !is.na(ppse_12_70_pae) & !is.na(structure_group) & aa == acceptor]
bg_af[, af_valid := !is.na(ppse_12_70_pae) & !is.na(structure_group) & aa == acceptor]

map_structure <- function(x) {
  fcase(
    x == "unstructured", "Unstructured",
    x == "HELX", "Alpha helix",
    x == "STRN", "Beta strand",
    x == "TURN", "Turn",
    x == "BEND", "Bend",
    default = NA_character_
  )
}
site_af[, af_structure := map_structure(structure_group)]
bg_af[, af_structure := map_structure(structure_group)]

acceptor_by_mod <- c(
  Kac = "K", Khib = "K", Kla = "K", Kcr = "K", Ksuc = "K", Kmal = "K",
  Kbhb = "K", Kinic = "K", Kpr = "K", Kbz = "K", Cpal = "C"
)
mod_order <- c("Kbz", "Kla", "Kbhb", "Kac", "Kcr", "Ksuc", "Kmal", "Kinic", "Khib", "Kpr", "Cpal")
structure_order <- c("Unstructured", "Alpha helix", "Beta strand", "Turn", "Bend")
feature_levels <- c(structure_order, "IDR", "High vs low exposure")
# Keep all seven prespecified features in the analysis and the 77-test BH
# correction. The formal panel displays the five contrasts that directly
# address disorder, major secondary structure and side-chain exposure; the
# finer turn and bend states remain available in the source table.
display_feature_levels <- c(
  "Unstructured", "Alpha helix", "Beta strand", "IDR", "High vs low exposure"
)

# Figure 2D: original Figure 2G-style structural-state composition.
site_comp <- site_af[af_valid & !is.na(af_structure), .N, by = .(group = display_mod, af_structure)]
bg_comp <- bg_af[af_valid & !is.na(af_structure), .N, by = .(acceptor, af_structure)]
bg_comp[, group := fifelse(acceptor == "K", "Unmodified K", "Unmodified C")]
composition_order <- c("Unmodified K", mod_order[mod_order != "Cpal"], "Unmodified C", "Cpal")
composition_observed <- rbind(
  site_comp,
  bg_comp[, .(group, af_structure, N)]
)
composition <- merge(
  CJ(group = composition_order, af_structure = structure_order, unique = TRUE),
  composition_observed,
  by = c("group", "af_structure"), all.x = TRUE
)
composition[is.na(N), N := 0L]
composition[, fraction := N / sum(N), by = group]
composition[, n_group := sum(N), by = group]
composition[, `:=`(
  display_order = match(group, composition_order),
  structure_index = match(af_structure, structure_order)
)]
setorder(composition, display_order, structure_index)
fwrite(
  composition,
  file.path(data_dir, "Figure2-D_AlphaFold_structural_composition_source.tsv"),
  sep = "\t", quote = FALSE
)

# Figure 2E: protein-stratified enrichment across structural states,
# independent long-IDR calls and conditional StructureMap side-chain exposure.
add_features <- function(dt) {
  dt <- copy(dt[af_valid == TRUE])
  dt[, `:=`(
    feature_Unstructured = af_structure == "Unstructured",
    feature_Alpha_helix = af_structure == "Alpha helix",
    feature_Beta_strand = af_structure == "Beta strand",
    feature_Turn = af_structure == "Turn",
    feature_Bend = af_structure == "Bend",
    feature_IDR = structural_context == "IDR",
    feature_High_exposure = ppse_12_70_pae <= 5
  )]
  dt
}
site_features <- add_features(site_af)
bg_features <- add_features(bg_af)
feature_columns <- c(
  "Unstructured" = "feature_Unstructured",
  "Alpha helix" = "feature_Alpha_helix",
  "Beta strand" = "feature_Beta_strand",
  "Turn" = "feature_Turn",
  "Bend" = "feature_Bend",
  "IDR" = "feature_IDR",
  "High vs low exposure" = "feature_High_exposure"
)

feature_counts_by_protein <- function(dt, feature) {
  eligible <- if (feature == "High vs low exposure") {
    copy(dt[structural_context != "IDR"])
  } else {
    copy(dt)
  }
  column <- feature_columns[[feature]]
  eligible[, feature_in := get(column) %in% TRUE]
  eligible[, .(feature_in = sum(feature_in), total = .N), by = uniprot_id]
}

protein_stratified_enrichment <- function(s, b, mod, aa_acceptor, feature) {
  site_counts <- feature_counts_by_protein(s, feature)
  background_counts <- feature_counts_by_protein(b, feature)
  setnames(site_counts, c("feature_in", "total"), c("site_in", "site_total"))
  setnames(background_counts, c("feature_in", "total"), c("background_in", "background_total"))
  strata <- merge(site_counts, background_counts, by = "uniprot_id", all = FALSE)
  n_matched_proteins <- nrow(strata)
  strata[, `:=`(
    site_out = site_total - site_in,
    background_out = background_total - background_in
  )]
  # Constant-feature strata carry no information for a within-protein contrast.
  strata <- strata[
    site_total > 0 & background_total > 0 &
      (site_in + background_in) > 0 & (site_out + background_out) > 0
  ]
  if (nrow(strata) == 0L) {
    stop("No informative matched proteins for ", mod, " / ", feature)
  }

  contingency <- array(0L, dim = c(2L, 2L, nrow(strata)))
  contingency[1L, 1L, ] <- strata$site_in
  contingency[1L, 2L, ] <- strata$site_out
  contingency[2L, 1L, ] <- strata$background_in
  contingency[2L, 2L, ] <- strata$background_out
  mh <- mantelhaen.test(contingency, correct = FALSE, conf.level = 0.95)
  mh_or <- unname(mh$estimate)
  mh_ci <- unname(mh$conf.int)

  site_in <- sum(strata$site_in)
  site_total <- sum(strata$site_total)
  background_in <- sum(strata$background_in)
  background_total <- sum(strata$background_total)
  data.table(
    display_mod = mod,
    acceptor = aa_acceptor,
    feature = feature,
    contrast = fifelse(
      feature == "High vs low exposure",
      "High exposure vs low exposure within non-IDR residues",
      paste0(feature, " vs all other mapped states")
    ),
    analysis = "Protein-stratified Cochran-Mantel-Haenszel",
    n_modified_proteins = uniqueN(s$uniprot_id),
    n_matched_proteins = n_matched_proteins,
    n_informative_proteins = nrow(strata),
    n_sites = site_total,
    n_background = background_total,
    site_in = site_in,
    site_out = site_total - site_in,
    background_in = background_in,
    background_out = background_total - background_in,
    site_fraction = site_in / site_total,
    background_fraction = background_in / background_total,
    odds_ratio = mh_or,
    ci_lower_95 = mh_ci[[1]],
    ci_upper_95 = mh_ci[[2]],
    log2_odds_ratio = log2(mh_or),
    p_value = mh$p.value
  )
}

enrichment <- rbindlist(lapply(mod_order, function(mod) {
  aa_acceptor <- acceptor_by_mod[[mod]]
  s <- site_features[display_mod == mod]
  modified_proteins <- unique(s$uniprot_id)
  b <- bg_features[acceptor == aa_acceptor & uniprot_id %chin% modified_proteins]
  rbindlist(lapply(feature_levels, function(feature) {
    protein_stratified_enrichment(s, b, mod, aa_acceptor, feature)
  }))
}))

# Retain the original proteome-wide background as a direction-sensitivity audit,
# while using the protein-stratified estimate in the main panel.
pooled_enrichment <- function(s, b, mod, aa_acceptor, feature) {
  site_counts <- feature_counts_by_protein(s, feature)
  background_counts <- feature_counts_by_protein(b, feature)
  site_in <- sum(site_counts$feature_in)
  site_total <- sum(site_counts$total)
  background_in <- sum(background_counts$feature_in)
  background_total <- sum(background_counts$total)
  tab <- matrix(c(
    site_in, site_total - site_in,
    background_in, background_total - background_in
  ), nrow = 2L, byrow = TRUE)
  ft <- fisher.test(tab, conf.level = 0.95)
  data.table(
    display_mod = mod,
    acceptor = aa_acceptor,
    feature = feature,
    analysis = "Proteome-wide pooled Fisher sensitivity",
    n_sites = site_total,
    n_background = background_total,
    site_in = site_in,
    site_out = site_total - site_in,
    background_in = background_in,
    background_out = background_total - background_in,
    site_fraction = site_in / site_total,
    background_fraction = background_in / background_total,
    odds_ratio = unname(ft$estimate),
    ci_lower_95 = unname(ft$conf.int[[1]]),
    ci_upper_95 = unname(ft$conf.int[[2]]),
    log2_odds_ratio = log2(unname(ft$estimate)),
    p_value = ft$p.value
  )
}

global_sensitivity <- rbindlist(lapply(mod_order, function(mod) {
  aa_acceptor <- acceptor_by_mod[[mod]]
  s <- site_features[display_mod == mod]
  b <- bg_features[acceptor == aa_acceptor]
  rbindlist(lapply(feature_levels, function(feature) {
    pooled_enrichment(s, b, mod, aa_acceptor, feature)
  }))
}))
enrichment[, p_value := pmax(p_value, .Machine$double.xmin)]
global_sensitivity[, p_value := pmax(p_value, .Machine$double.xmin)]
enrichment[, fdr := p.adjust(p_value, method = "BH")]
global_sensitivity[, fdr := p.adjust(p_value, method = "BH")]
enrichment[, `:=`(
  neglog10_fdr = pmin(-log10(pmax(fdr, .Machine$double.xmin)), 50),
  direction = fifelse(log2_odds_ratio >= 0, "Enriched", "Depleted"),
  display_order = match(display_mod, mod_order),
  feature_index = match(feature, feature_levels)
)]
global_sensitivity[, `:=`(
  neglog10_fdr = pmin(-log10(pmax(fdr, .Machine$double.xmin)), 50),
  direction = fifelse(log2_odds_ratio >= 0, "Enriched", "Depleted"),
  display_order = match(display_mod, mod_order),
  feature_index = match(feature, feature_levels)
)]
direction_audit <- global_sensitivity[, .(
  display_mod, feature,
  global_odds_ratio = odds_ratio,
  global_log2_odds_ratio = log2_odds_ratio,
  global_fdr = fdr,
  global_direction = direction
)]
enrichment <- merge(enrichment, direction_audit, by = c("display_mod", "feature"), all.x = TRUE)
enrichment[, direction_stable_vs_global := direction == global_direction]
setorder(enrichment, display_order, feature_index)
setorder(global_sensitivity, display_order, feature_index)
fwrite(
  enrichment,
  file.path(data_dir, "Figure2-E_StructureMap_enrichment_source.tsv"),
  sep = "\t", quote = FALSE
)
fwrite(
  global_sensitivity,
  file.path(data_dir, "Figure2-E_proteomewide_sensitivity.tsv"),
  sep = "\t", quote = FALSE
)

mapping_qc <- rbind(
  site_af[, .(
    source = "Modified sites", total = .N, af_mapped = sum(af_valid),
    residue_mismatch = sum(!is.na(aa) & aa != acceptor), missing_af = sum(is.na(ppse_12_70_pae))
  )],
  bg_af[, .(
    source = "Unmodified background", total = .N, af_mapped = sum(af_valid),
    residue_mismatch = sum(!is.na(aa) & aa != acceptor), missing_af = sum(is.na(ppse_12_70_pae))
  )]
)
fwrite(mapping_qc, file.path(data_dir, "Figure2-DE_AlphaFold_mapping_qc.tsv"), sep = "\t", quote = FALSE)
mapping_by_group <- rbind(
  site_af[, .(
    source = "Modified sites", group = display_mod, total = .N,
    af_mapped = sum(af_valid), residue_mismatch = sum(!is.na(aa) & aa != acceptor),
    missing_af = sum(is.na(ppse_12_70_pae))
  ), by = display_mod][, display_mod := NULL],
  bg_af[, .(
    source = "Unmodified background",
    group = fifelse(acceptor == "K", "Unmodified K", "Unmodified C"),
    total = .N, af_mapped = sum(af_valid),
    residue_mismatch = sum(!is.na(aa) & aa != acceptor),
    missing_af = sum(is.na(ppse_12_70_pae))
  ), by = acceptor][, acceptor := NULL]
)
mapping_by_group[, mapped_fraction := af_mapped / total]
mapping_by_group[, mapping_order := match(group, composition_order)]
setorder(mapping_by_group, mapping_order)
mapping_by_group[, mapping_order := NULL]
fwrite(
  mapping_by_group,
  file.path(data_dir, "Figure2-DE_AlphaFold_mapping_by_group.tsv"),
  sep = "\t", quote = FALSE
)

font_family <- "Arial"
font_postscript <- "ArialMT"
font_px <- 14
panel_c_pt <- 14
panel_c_legend_pt <- 14
panel_c_width_mm <- 140
panel_c_height_mm <- 140
panel_c_only <- identical(Sys.getenv("FIGURE2_PANEL_C_ONLY"), "1")
if (!any(systemfonts::font_info(font_family)$name == font_postscript)) stop("Arial did not resolve to ArialMT.")

theme_f2 <- function() {
  theme_classic(base_size = font_px, base_family = font_family) +
    theme(
      text = element_text(family = font_family, size = font_px, colour = "black"),
      axis.title = element_text(size = font_px, colour = "black"),
      axis.text = element_text(size = font_px, colour = "black"),
      axis.line = element_line(linewidth = 0.75, colour = "black"),
      axis.ticks = element_line(linewidth = 0.75, colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(size = font_px, face = "plain", colour = "black"),
      panel.grid = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = font_px, colour = "black"),
      legend.text = element_text(size = font_px, colour = "black"),
      legend.key = element_blank(),
      plot.margin = margin(3, 5, 3, 3, unit = "mm")
    )
}

structure_palette <- c(
  "Unstructured" = "#A9AFB5", "Alpha helix" = "#4778A8",
  "Beta strand" = "#5B8E55", "Turn" = "#D39A44", "Bend" = "#B24745"
)
d_plot <- copy(composition)
d_plot[, group := factor(group, levels = composition_order)]
# Reverse levels so Unstructured is placed at the bottom of each stack.
d_plot[, af_structure := factor(af_structure, levels = rev(structure_order))]
p_d <- ggplot(d_plot, aes(group, fraction, fill = af_structure)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.18) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(values = structure_palette, breaks = structure_order, name = NULL) +
  labs(x = NULL, y = "Distribution of acceptor sites (%)") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_f2() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

e_plot <- copy(enrichment[feature %chin% display_feature_levels])
e_plot[, display_mod := factor(display_mod, levels = rev(mod_order))]
e_plot[, feature := factor(feature, levels = display_feature_levels)]
e_plot[, significance_symbol := fifelse(fdr < 0.05, "*", "")]
lim <- max(abs(e_plot$log2_odds_ratio[is.finite(e_plot$log2_odds_ratio)]), na.rm = TRUE)
p_e <- ggplot(e_plot, aes(feature, display_mod)) +
  geom_tile(aes(fill = log2_odds_ratio), colour = "white", linewidth = 0.3) +
  geom_text(
    aes(label = significance_symbol), family = font_family,
    fontface = "bold", size = 14 / ggplot2::.pt, colour = "black", vjust = 0.62
  ) +
  scale_fill_gradient2(
    low = "#356AA0", mid = "white", high = "#B13F3D", midpoint = 0,
    limits = c(-lim, lim), oob = squish,
    breaks = c(-lim, 0, lim),
    labels = c(
      sprintf("-%.1f\nDepleted", lim),
      "0\nNull",
      sprintf("%.1f\nEnriched", lim)
    ),
    name = "log2(common OR)"
  ) +
  scale_x_discrete(
    labels = c(
      "Unstructured" = "Unstructured",
      "Alpha helix" = "Alpha helix",
      "Beta strand" = "Beta strand",
      "IDR" = "IDR",
      "High vs low exposure" = "High exposure"
    ),
    expand = expansion(add = 0)
  ) +
  scale_y_discrete(expand = expansion(add = 0)) +
  labs(x = NULL, y = NULL) +
  theme_f2() +
  theme(
    text = element_text(
      family = font_family, size = panel_c_pt,
      colour = "black", lineheight = 1
    ),
    axis.title = element_text(size = panel_c_pt, colour = "black"),
    axis.text = element_text(size = panel_c_pt, colour = "black"),
    axis.text.x = element_text(
      size = panel_c_pt, angle = 45, hjust = 1, vjust = 1
    ),
    axis.line = element_blank(),
    axis.ticks = element_line(linewidth = 0.45, colour = "black"),
    axis.ticks.length = grid::unit(0.55, "mm"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
    legend.title = element_text(
      size = panel_c_legend_pt, colour = "black",
      margin = margin(0, 12, 0, 0, unit = "mm")
    ),
    legend.text = element_text(size = panel_c_legend_pt, colour = "black"),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "right",
    legend.box.just = "right",
    legend.location = "plot",
    legend.margin = margin(1.0, 12, 0, 0, unit = "mm"),
    legend.box.spacing = grid::unit(0.1, "mm"),
    legend.spacing.x = grid::unit(0.45, "mm"),
    legend.spacing.y = grid::unit(0.1, "mm"),
    legend.key = element_blank(),
    plot.margin = margin(3, 3, 4, 5, unit = "mm")
  ) +
  guides(
    fill = guide_colorbar(
      order = 1, title.position = "left", title.hjust = 1, title.vjust = 0.5,
      label.position = "bottom",
      barwidth = grid::unit(45, "mm"), barheight = grid::unit(3.5, "mm")
    )
  )

bar_data <- copy(enrichment)
bar_data[, display_mod := factor(display_mod, levels = mod_order)]
bar_data[, `:=`(
  ci_lower_log2 = log2(ci_lower_95),
  ci_upper_log2 = log2(ci_upper_95)
)]
short_feature <- c(
  "Unstructured" = "Unstr.", "Alpha helix" = "Helix", "Beta strand" = "Strand",
  "Turn" = "Turn", "Bend" = "Bend", "IDR" = "IDR",
  "High vs low exposure" = "High/low SA"
)
bar_data[, feature_short := factor(unname(short_feature[feature]), levels = unname(short_feature[feature_levels]))]
p_e_bar <- ggplot(bar_data, aes(feature_short, log2_odds_ratio)) +
  geom_hline(yintercept = 0, linewidth = 0.45, colour = "black") +
  geom_errorbar(aes(ymin = ci_lower_log2, ymax = ci_upper_log2), width = 0.18, linewidth = 0.55) +
  geom_point(aes(fill = direction), shape = 21, size = 2.6, stroke = 0.55, colour = "black") +
  facet_wrap(vars(display_mod), ncol = 2) +
  scale_fill_manual(values = c("Enriched" = "#B24745", "Depleted" = "#4778A8"), name = NULL) +
  labs(x = NULL, y = "log2 odds ratio") +
  theme_f2() +
  theme(
    axis.text.x = element_text(angle = 50, hjust = 1),
    panel.spacing = grid::unit(4, "mm")
  ) +
  guides(fill = guide_legend(nrow = 1))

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
    family = pdf_family, onefile = TRUE,
    useDingbats = FALSE, bg = "white"
  )
  pdf_plot <- inherit_pdf_device_font(plot)
  print(pdf_plot)
  dev.off()
  ragg::agg_png(paste0(prefix, ".png"), width = width_mm, height = height_mm,
    units = "mm", res = 300, background = "white")
  print(plot); dev.off()
}

if (!panel_c_only) {
  save_pub(p_d, "Figure2-D_AlphaFold_structural_composition", 183, 145)
}
save_pub(
  p_e, "Figure2-C_StructureMap_enrichment",
  panel_c_width_mm, panel_c_height_mm,
  svg_declared_family = font_postscript,
  pdf_type1_family = font_postscript
)
c_pdf_strings <- system2(
  "strings", shQuote(file.path(figure_dir, "Figure2-C_StructureMap_enrichment.pdf")),
  stdout = TRUE, stderr = FALSE
)
if (!any(grepl("/BaseFont /ArialMT", c_pdf_strings, fixed = TRUE))) {
  stop("Final Figure 2C PDF did not use the direct Type 1 ArialMT font.")
}
if (!panel_c_only) {
  save_pub(p_e_bar, "Figure2-S3_StructureMap_enrichment_bars", 183, 430)
}

status_counts <- status_dt[, .N, by = status][order(status)]
writeLines(c(
  "# AlphaFold/StructureMap extension",
  "",
  sprintf("- Protein coverage with valid pPSE and CIF structural groups: %.2f%%.", 100 * coverage),
  sprintf("- Modified-site mapping: %s / %s.", format(mapping_qc[source == "Modified sites", af_mapped], big.mark = ","),
    format(mapping_qc[source == "Modified sites", total], big.mark = ",")),
  sprintf(
    "- Final Figure 2C is %.0f x %.0f mm; axes and legends are %.1f/%.1f pt.",
    panel_c_width_mm, panel_c_height_mm, panel_c_pt, panel_c_legend_pt
  ),
  "- pPSE: StructureMap v0.0.10 algorithm, 12-A radius, 70-degree angle and PAE-aware distance filtering.",
  "- Exposure contrast: high (pPSE <=5) versus low (pPSE >5) exposure after excluding IDR residues.",
  "- IDR: independent 3/8 consensus, continuous length >=20 aa.",
  "- AlphaFold structural states were read from CIF _struct_conf and collapsed to unstructured, HELX, STRN, TURN and BEND.",
  "- Main enrichment estimates used same-protein unmodified K/C backgrounds and Cochran-Mantel-Haenszel tests stratified by UniProt protein.",
  "- Odds ratios are common protein-stratified estimates with 95% confidence intervals; FDR was controlled by Benjamini-Hochberg correction.",
  "- Figure 2C uses a single compact colour guide aligned at the upper right, with its title to the left of the colour bar.",
  "- The colour key defines depletion, the OR = 1 null and enrichment; an asterisk marks BH-significant tests (FDR < 0.05).",
  "- Proteome-wide same-acceptor Fisher tests were retained only as a direction-sensitivity audit.",
  "",
  "## Fetch status",
  paste0("- ", status_counts$status, ": ", format(status_counts$N, big.mark = ","))
), file.path(report_dir, "StructureMap_extension.md"), useBytes = TRUE)

idr_audit <- enrichment[feature == "IDR"][order(-odds_ratio)]
exposure_audit <- enrichment[feature == "High vs low exposure"]
writeLines(c(
  "# Figure 2C statistical audit",
  "",
  "- Main model: same-protein unmodified acceptor background with UniProt-stratified Cochran-Mantel-Haenszel inference.",
  "- Exposure model: high versus low pPSE among non-IDR residues only.",
  sprintf("- Direction agreed with the proteome-wide sensitivity analysis for %d/%d contrasts.",
    sum(enrichment$direction_stable_vs_global), nrow(enrichment)),
  sprintf("- IDR direction agreement: %d/%d; exposure direction agreement: %d/%d.",
    sum(idr_audit$direction_stable_vs_global), nrow(idr_audit),
    sum(exposure_audit$direction_stable_vs_global), nrow(exposure_audit)),
  sprintf("- Strongest matched IDR enrichment: %s, OR %.2f (95%% CI %.2f-%.2f), FDR %.2g.",
    idr_audit[1, display_mod], idr_audit[1, odds_ratio], idr_audit[1, ci_lower_95],
    idr_audit[1, ci_upper_95], idr_audit[1, fdr]),
  sprintf("- Strongest matched IDR depletion: %s, OR %.2f (95%% CI %.2f-%.2f), FDR %.2g.",
    idr_audit[.N, display_mod], idr_audit[.N, odds_ratio], idr_audit[.N, ci_lower_95],
    idr_audit[.N, ci_upper_95], idr_audit[.N, fdr]),
  "- Direction changes after matching indicate substrate-protein composition effects; the matched model is the inferential main analysis and the global model is retained as sensitivity evidence."
), file.path(report_dir, "Figure2-C_statistical_audit.md"), useBytes = TRUE)

message("AlphaFold/StructureMap panels complete.")
