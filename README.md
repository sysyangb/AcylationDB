# AcylationDB Figures 1–3

This repository contains the final plotting code, direct plotting inputs, and
final PDF/PNG outputs for Figures 1–3 of the AcylationDB project.

## Repository structure

```text
.
├── README.md
├── Figure1.png
├── Figure2.png
├── Figure3.png
├── Figure1/
│   ├── scripts/
│   ├── data/
│   └── figures/
├── Figure2/
│   ├── scripts/
│   ├── data/
│   ├── figures/
│   └── reports/
└── Figure3/
    ├── scripts/
    ├── data/
    └── figures/
```

- `scripts/` contains the final panel plotting scripts.
- `data/` contains only the files directly required by those scripts.
- `figures/` contains the final independent panel outputs in PDF and PNG.
- `Figure1.png`, `Figure2.png`, and `Figure3.png` are the final assembled
  figure previews.

Backups, caches, database files, editable artwork, manuscript documents,
supplementary figures, and unrelated source datasets are intentionally excluded.

## Figure overview

### Figure 1 — AcylationDB landscape and coverage

Figure 1 summarizes the acylation landscape, dataset-level protein and site
counts, protein site-count distribution, pathway enrichment, regulators, and
cross-database site coverage.

Regenerate panels A–F from the repository root:

```bash
Rscript Figure1/scripts/run_all_Figure1_panels.R
```

### Figure 2 — Sequence, structural, and evolutionary context

Figure 2 covers sequence context, local disorder propensity, StructureMap
enrichment, evolutionary conservation, and modification interplay.

Regenerate the final panels from the repository root:

```bash
Rscript Figure2/scripts/02_plot_core_panels.R
Rscript Figure2/scripts/04_plot_ppse_extension.R
Rscript Figure2/scripts/14_plot_modification_interplay.R
```

These commands generate panels A/B/D, C, and E, respectively. The deposited
compressed annotation tables are processed plotting inputs required by the
Figure 2 scripts; the original databases and upstream raw datasets are not
included.

### Figure 3 — Disease-associated acylation

Figure 3 summarizes disease-linked acylation evidence, functional groups,
somatic/germline overlap, recurrent sites, and the NPM1 K239Kla example.

Regenerate panels B–E first, then the final revised panel A:

```bash
Rscript Figure3/scripts/plot_Figure3_A_to_E.R --panel=BCDE
Rscript Figure3/scripts/plot_Figure3A_teacher_revision.R
```

The second command synchronizes the final revised Figure 3A PDF and PNG into
`Figure3/figures/`.

## Software and export requirements

The plotting workflow uses R with the following packages:

- `data.table`
- `ggplot2`
- `patchwork`
- `scales`
- `ragg`
- `systemfonts`
- `svglite` (required by the Figure 2 scripts)

Figure 2 also requires a Unix-like `gzip` command for reading compressed TSV
inputs.

Formal panel PDFs use R's direct Type 1 PDF device with `ArialMT` and
`useDingbats = FALSE`. PNG outputs use the installed Arial family through the R
graphics workflow. Reproduction therefore requires the Arial font family with
the `ArialMT` PostScript name.

## Scope and provenance

This is a focused figure-reproduction bundle. It preserves the final local
directory layout while including only the code, direct plotting inputs, and
final outputs needed for Figures 1–3. The source AcylationDB databases and large
upstream datasets are outside the scope of this repository.
