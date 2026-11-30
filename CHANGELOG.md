# Changelog

## Unreleased — Explorer brand, evidence overview and workspaces, 2026-11-30

- Brand the report with the CholeraFlow logo: a transparent wordmark lockup in the
  navigation, the emblem in the hero, collapsed rail and favicon, and the primary
  logo on printed reports. Images are derived reproducibly from `assets/cholera_logos`
  (`scripts/prepare_report_brand.py`) and embedded as `data:` PNGs (~31 KB in total).
- Add a cohort evidence matrix to the executive overview: every sample on one row,
  30 supplied evidence fields grouped by source, cell-level tooltips, column
  coverage bars, row selection and SVG/PNG/CSV export; it scales by merging runs.
- Rebuild the sample record drawer (profile strip, record coverage, structured QC,
  characterisation, marker and comparative tabs, closest samples by supplied
  distance) and add a side-by-side comparison of two samples with differences
  highlighted and their supplied SNP and cgMLST distances.
- Turn search into a command palette (Ctrl/⌘+K): samples, filter values, sections,
  figures and real actions (themes, layouts, presentation, print, every download).
- Upgrade the phylogenetic explorer into a workspace: layout switcher including a
  clearly labelled topology-only view, colour tips by any recorded field, shading of
  reported multi-sample clusters, per-figure zoom/find/label/track toolbar.
- Show every report sample in the species and typing profile (samples without a
  characterisation record were previously omitted) and mark the CTX/SXT calls that
  another source contradicts; no call is reinterpreted or preferred.
- Use whole-number axes for count charts and the shared figure toolbar for older
  charts; improve metadata chart legibility and legends; fix mobile overflow in the
  tree workspace.
- Reduced motion now disables transitions and animations instead of shortening them
  (a 0.01 ms duration still turned every style change into a transition).
- Browser checks route-block network requests so WebKit can be tested from `file://`.

## Unreleased — scientific figure refinement, 2026-11-27

- Rework all shared figures with legible labels, consistent axes and direct values;
  add a consolidated QC board, adaptive metadata composition and a collection timeline.
- Introduce source-valued SVG distance maps, explicit marker-state matrices,
  typing profiles and annotated rectangular/circular tree workspaces with visible legends.
- Preserve original branch lengths/root stems, matrix cells, evidence denominators,
  unavailable states and observed forest edges; extend presentation regression coverage.

## Unreleased — Genomic Surveillance Explorer, 2026-11-27

- Introduce an offline application shell with grouped navigation, sample search,
  linked selection, metadata filters, detail tabs, light/dark themes and print views.
- Add an original vector workflow, sample and evidence coverage views, explicit
  singleton-component reporting, and local downloads of records, matrices,
  Newick, network edges and the workflow schematic.
- Surface discordant CTX/SXT-related records and failed-QC comparative inclusion
  for review, preserving both source calls and existing scientific methods.
- Use direct marks and exact observed-distance categories for small cohorts;
  keep complete matrix data embedded for offline downloads when display is bounded.
- Fix duplicate XML namespaces in standalone SVG exports, retain complete figure
  captions, embed asset licences and improve tablet/mobile toolbar layout.
- Add reporting regressions and file-based browser/scale validation tools.

## Unreleased — pipeline improvement, 2026-10-28

### Correctness and execution

- Use all recombination-masked polymorphic sites for SNP distances, retaining
  singleton variants. **Distances and cluster membership can differ from prior
  PIS-only runs; reassess scientific comparisons. Thresholds are unchanged.**
- Preserve distances/clustering when no PIS sites exist, skipping tree inference.
- Honor local AMR, VirulenceFinder and mapping/phylogeny switches, and permit
  SNP clustering when cgMLST is disabled.
- Reject malformed distance matrices, ambiguous inputs, duplicate metadata,
  invalid coordinates and unimplemented feature requests explicitly.
- Keep missing AMR sources distinct from negative results; preserve sample
  rows when AMRFinderPlus is unavailable and reject incomplete assembly outputs.
- Make validation inspect host CSV-referenced files, restore utility executable
  permissions, gate snippy-core on sequence-QC aggregation, propagate ordinary
  snippy-core failures, and bound IQ-TREE2 threads with a fixed seed.
- Correct claims about phylogenetic inclusion and connected-component distances
  in reports; record the actual configured reference instead of assuming one.

### Documentation, reproducibility and maintenance

- Add graphical Newick trees with preserved branch lengths/topology, tip search,
  zoom and valid SVG exports. Extend the report with 19 chart panels, source-data
  tables, exact-ID sample records, cgMLST heatmaps, sequence-QC details, IQ-TREE
  diagnostics and report-input SHA-256 provenance. Keep missing values explicit.
- Modernize the final offline report with a responsive dashboard, availability
  badges, section navigation, filterable/sortable tables, CSV export, keyboard
  access and print/PDF styles. Keep unavailable AMR cells distinct from negative
  results, embed all assets, and escape metadata and spreadsheet formulas.
- Rewrite root/database/reference READMEs and implementation/operating guides;
  document the compressed companion FASTA and remaining scientific limitations.
- Add reference/input/manifest hashes, effective run parameters and execution
  diagnostics; provide a prebuilt-report-image recipe for offline deployment.
- Add Python regressions, synthetic Nextflow integration checks, and CI on
  Python 3.11 / Java 21 / Nextflow 24.10.5.
- Implement two-hour OpenAI Codex maintenance with restricted patches, independent
  validation, separate PR publication, a pending-PR guard and no automatic merge.
- Review the supplied BACASS 2.6.0 archive as a template without replacing the
  scientific backbone, reference content, QC cutoffs or 1,128-locus cgMLST scheme.

## 0.2.0 — 2026-08-25

This maintenance release focuses on reproducibility, database provenance,
scientific documentation correctness, regression fixes, and safe GitHub
maintenance automation.

### Corrected

- Fixed `--use_case` validation operator precedence in `main.nf`.
- Corrected EnteroBase Vibrio cgMLST documentation to
  `VIBwgMLST.cgMLSTv1` with 1,128 loci and a prepared chewBBACA schema path.
- Standardized ResFinder and VirulenceFinder local database paths and pinned
  their container tags to the versions already declared by the modules.
- Made the Bactopia executable portable (`bactopia` from `PATH` by default)
  while preserving support for an explicit executable path.
- Fixed SNP-distance sample-name normalization when Snippy emits `_snippy`
  suffixes, with collision protection and regression tests.
- Prevented report generation from interpreting an all-`not_run` typing table as
  a biological species-confirmation failure.
- Updated Jinja2 to 3.1.6 and documented the remaining strict-offline container
  limitation.

### Added

- `scripts/setup_databases.py` for reproducible ResFinder, VirulenceFinder, and
  EnteroBase cgMLST setup with provenance recording and a scientific locus-count
  guard.
- `AGENTS.md` with repository-specific Codex engineering and scientific rules.
- GitHub CI for Python tests and Nextflow configuration validation with Java 21.
- A guarded weekly OpenAI Codex GitHub Action that proposes tested pull requests
  and never auto-merges to `main`.
- Dependency manifests and database/offline/maintenance documentation.

### Scientific safety

- No outbreak SNP/cgMLST thresholds, reference genome, QC thresholds, AMR
  interpretation thresholds, or biological results were changed in this
  release.
- The custom cholera marker references remain a locally curated data set and
  require validation against independently characterised controls before
  production interpretation.
