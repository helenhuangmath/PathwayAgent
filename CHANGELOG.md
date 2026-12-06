# Changelog

## Unreleased

### Fixed (review of 2026-12-06)

- **Two lists with one name no longer share one result.** Results were found by list name, so a second
  list with the same name received the first one's tables. A later duplicate is now renamed (`name_2`)
  and the run says so. Names that differ only in characters not allowed in a folder name (`up genes` /
  `up_genes`), or only in case, keep their names and get separate folders (`up_genes`, `up_genes_2`);
  before, the second list overwrote the files of the first. `manifest.json` records each list's folder.
- **Excel upload in the web app.** `POST /api/v1/jobs/upload` read a workbook as text, so every "gene"
  was unmapped and the job still ended as `done`. Uploads go through the same reader as the command line
  (`.xlsx` and `.xls`, any case); a file that is not a workbook is refused with status 400.
- **`--alpha` is used everywhere.** The "significant" count per tool (tool table, progress, API) and
  the figures 03, 04, 07 and the per-tool figures used 0.05 whatever the run's alpha was. The g:Profiler
  evidence request for large queries uses the run's alpha too.
- **Tables written by R are read.** `write.table()` output, where the header is one field shorter than
  the rows because the row names have no column name, is read as a table with the genes in the first
  column (before: "Expected 3 fields in line 2, saw 4").
- **One line of numeric gene IDs is one list** (before: one single-gene list per ID).
- **A gene listed twice in a ranked list keeps its most extreme score** (before: the highest, so a
  strongly negative score could be dropped); the run notes how many rows this concerns.
- **The report prints the true run time.** Report and summary showed the tool time as "total" because
  they were written before the total was known.
- **Term names cannot break the report.** The network data embedded in the page is escaped for a
  `<script>` element, and the tooltip is built as text, not as HTML.
- **Web API.** An empty tool or database selection is refused (400) instead of silently running the
  standard preset or nothing. The progress stream continues after `Last-Event-ID` when the browser
  reconnects, instead of replaying every event. Finished jobs beyond the last 50 are dropped from memory.
  Two runs started in the same second get different result folders.

### Report, figures and web app

- **Report: key findings first.** Each list's tab opens with its key findings (top themes with tier,
  databases, tool support and core genes; key genes), also printed in `summary.txt`.
- **Report: side bar.** Each list's tab has a side bar with a link to every result block (key findings,
  consensus pathways, themes, interactive network, key genes, each tool, ID mapping, files). It stays in
  view while the page scrolls, marks the block being read, and opens a folded block when its link is used.
- **Messages have levels.** Errors and warnings are banners; notes that need no action (the default
  background, clusterProfiler agreeing with local ORA, a few unmapped genes) are folded into one line.
  A message about one list is shown in that list's tab. `Note` in `core/schema.py` is a `str` with a
  `level`; `manifest.json` and the API list them under `notes`.
- **The interactive theme network is part of the page**: shown open, with theme titles, a search box
  (pathway or gene), a tier key, zoom and "all labels". It no longer loads Cytoscape.js from a CDN, so
  the report works without a network connection. `theme_network.cyjs` is still written for Cytoscape.
- **Tables** have a filter box, tier buttons, a sort arrow on the active column, readable headers with
  an explanation on hover, and sort fractions such as `3/5` and empty cells correctly.
- **Every figure has a caption** saying how to read it; a click opens it full size.
- **Figure 01**: all bars are drawn solid; the tier is no longer shown by the bar's opacity (it is in the
  tables and in the node outlines of figure 02).
- **Figure 02 and the per-tool networks**: single-term themes are drawn as a compact block.
- **Figures 05 and 06**: only genes and themes that have a mark are drawn (no empty row or column). For
  a plain gene list the colour of figure 05 is the number of tools that report the gene. Text is 11 pt
  (gene symbols 13 pt, title 12 pt) and the theme labels are set at 45 degrees.
- **Figure 08**: the legend lists only the map clusters that hold a significant term, each named by its
  top significant term (before: every cluster, named by automatic keywords).
- **Web app**: a preview says how the input is read before anything runs (`POST /api/v1/preview`); a
  progress bar counts finished tools and groups them by list; tools are shown by their names (Local ORA,
  not `local_ora`); problems appear in the page instead of a dialog; results have key findings, sortable
  and filterable tables, download buttons and a button to the full report.

- **The web app starts on Windows and on any Mac.** `PathwayAgent.bat` is a double-click launcher for
  Windows, the counterpart of `PathwayAgent.command`: it creates the environment on first use, builds
  the library and starts the app. The macOS launcher also looks for Python in the Homebrew and
  python.org folders and opens the download page when none is found. Not yet run on a Windows machine;
  the CI job `cross-platform` installs the package and runs the smoke test on Windows and macOS.
- **`serve` handles a busy port.** If PathwayAgent already runs on the port, a second `serve` opens it in
  the browser and exits. If another program holds the port, `serve` takes the next free one and prints
  the address. With `--host 0.0.0.0` the browser opens `127.0.0.1`.
- **Portability fixes.** Text files are read and written as UTF-8 on every system (before, Windows used
  its code page, which fails on the symbols in the report). The command line prints its progress symbols
  on a Windows console. `Rscript` is taken from `PATH` when `PATHWAYAGENT_RSCRIPT` is not set (before,
  only `/usr/local/bin/Rscript`). A background or profile file saved with a byte-order mark is accepted.
- **Default background: all protein-coding genes.** Without `--universe`, the background is the
  protein-coding genes of the organism's reference genome annotation (mouse: MGI feature types "protein
  coding gene", "gene segment" and "polymorphic pseudogene"; human: HGNC locus types "gene with protein
  product", "immunoglobulin gene", "T cell receptor gene" and "complex locus constituent"). Before, it was every gene annotated in the selected databases. The local tools,
  `clusterprofiler` and `fgsea` use it; `clusterprofiler_go` and `reactomepa` now receive it too (before,
  they used their own annotation as background when no background was supplied). The web services keep
  their own default. List genes that are not protein-coding are outside the default background; the run
  warns how many per list. A library without feature types in its gene table falls back to the annotated
  genes. `GeneSetLibrary.default_universe()` is renamed `annotated_genes()`; `protein_coding_genes()` is
  new. `PROTEIN_CODING_TYPES` in `config.py` holds the feature types.

## 1.1.0 

Package metadata, citation and the Python API reference use 1.1.0. The latest published GitHub
release is still v1.0.1 until v1.1.0 is tagged.

### Fixed in this release (open items of the 2026-12-02 round)

- **Enrichr and STRING apply the user background.** With `--universe`, `enrichr` sends the list and the
  background to Enrichr's background endpoint (speedrichr; mouse input: human orthologs for the
  human-symbol libraries) and `string` sends the background as `background_string_identifiers`. Both
  test only the list genes inside the background, as the local tools do. The background warning now
  names only `reactome` and `metascape`.
- **Enrichr rate limits (HTTP 429).** Retries wait for the exponential backoff even when the server asks
  for a shorter `Retry-After`, up to about one minute, and requests to one service are paced. Before,
  four 1-second retries ran out in about 5 s.
- **g:Profiler ordered query on genome-wide tables.** The ordered query sends the top 5,000 ranked genes
  (the cut that `local_mhg` uses); for queries above 1,000 genes the per-gene evidence is fetched for the
  terms with adjusted P < 0.05 only. The answer for a 12,000-gene table was over 1 GB and 96 s.
  `methods.txt` states the cut when it applied.
- **Mx1 and other polymorphic pseudogenes are mapped.** The mouse gene table keeps MGI markers of feature
  type "polymorphic pseudogene" (86 loci, among them Mx1, Mx2, Oas1b, Cxcl11, H2-Ea, Cd1d2), and any
  symbol used by the gene sets maps to itself. Rebuild the library (`pathwayagent db build`) to refresh
  the gene table; the mapper fix works on an existing library.
- **local_gsea: one null model for all databases.** blitzGSEA fits its null model on set sizes up to the
  largest set it is given; the null of the first database was reused for the others and extrapolated for
  larger sets. All selected databases are now scored in one call (sets reduced to the ranked genes and
  filtered by size); adjusted P values are still computed per database.
- **GSEA dot plot.** For `local_gsea` and `fgsea` the x axis is the NES and the dot size the number of
  leading-edge genes, instead of "set size / ranked genes".
- **Web page.** The form has fields for pathways of interest and the project note (the API took both).
- **R tools with a user background.** `clusterprofiler`, `clusterprofiler_go` and `reactomepa` now receive only
  the list genes inside the background. clusterProfiler counts list genes outside the universe in the query
  size, so with a 12,000-gene background `clusterprofiler` reported 0 significant terms where `local_ora`, the
  same test on the same sets, reported 41; they now agree to 1e-14. The replicate note says "DIFFER" when the
  P values of a replicate do not agree, instead of always "agree". A term listed twice by one tool no longer
  ends the run with a broadcasting error (seen with R installed and a background).
- **R worker pool.** The R tools run in up to 4 R processes (the available CPUs, at least 2;
  `PATHWAYAGENT_R_WORKERS` overrides). With 2 the last R task of a three-list run passed the 60 s deadline.
- **Nothing mapped.** When no input gene maps to the organism, the command writes its report and then
  ends with an error and exit code 1 (before: exit code 0).
- `local_gsea` works again with blitzgsea 1.3.54 and is reproducible: it runs in a single process with a fixed seed, one list at a time.
- A genome-wide ranked table (1,000 or more ranked genes) is no longer tested by the over-representation tools; they are reported as `skipped` with the reason. Consensus results for DE tables change accordingly.
- Ranked lists with unmapped genes no longer break the web tools.
- R tools: Rscript and its packages are probed once; a missing package gives `skipped: R package X missing` at once, and a worker that dies reports R's own error. A tool that passes the deadline no longer keeps the command alive.
- DE tables: the gene column is found by header; adjusted-P columns are used when there is no raw P column (with a warning); a wide table without a recognised column is rejected instead of being ranked by its first numeric column; one comma-separated line is one gene list; an empty file ends with "No genes found".
- `key_genes.tsv` has no `driver_of` column and figure 05 no `*` mark. `themes.tsv` gained `best_local_term` and `fragile`.
- `consensus_terms.tsv` gained `pathway_of_interest`; the profile's `pathways_of_interest` and free-text `background` note are now used (highlighting and report text only).
- With `--universe`, the run names the tools that did not apply the background (now `reactome` and `metascape`; Enrichr and STRING apply it since the fix above).
- g:Profiler rows have an empty `pval` (the service returns adjusted P only); they are ranked by adjusted P as before.
- Figures use Arial when installed, otherwise the first installed substitute; the theme x tool figure no longer collapses with a single tool.
- New optional extra `landscape` (scikit-learn); `blitzgsea>=1.3.54,<1.4`.
- Documentation: the ROBUST rule is stated as coded; DE-table ranking, background handling, 220-dpi previews.

## 1.0.1 

### Added

- Multi-tool pathway analysis pipeline.
- Local and web enrichment adapters.
- Cross-tool consensus scoring, theme grouping, key-gene ranking, figures, HTML report, CLI, REST API, and local web app.
- Offline unit and validation tests.
- Bundled example inputs in the web app ("Or load test data" menu), served from `/examples`.
- Example figures and captions in README and TUTORIAL (`docs/figures/`, 300-dpi PNG).
- Documentation site (MkDocs Material) with introduction, quick start, tutorial, user guide and Python API,
  deployed to GitHub Pages by `.github/workflows/docs.yml`.
- "Launch web app" page on the documentation site that detects a locally running PathwayAgent and opens it,
  and `PathwayAgent.command`, a double-click launcher (macOS) that installs on first use and starts the web app.
  The health endpoint is readable cross-origin for this purpose; no other endpoint is.

### Changed
- Repository split into `github_repo/` (code, tests, docs, small example data) and a sibling `large_data/` folder (gene-set library, results, build artifacts, browser-prototype databases); `pathwayagent.config` finds the sibling automatically, or use `PATHWAYAGENT_DATA`.
- Figure text enlarged by one point (9–10 pt Arial) for readability.
- Web app and HTML report restyled with a flat Bootstrap-3 "Flatly" look (fixed dark navbar, wordmark banner, pill tabs, panels, dashed footer), with Help and About panels and a citation/contact footer.
- MIT license, author and citation metadata (`LICENSE`, `CITATION.cff`, `pyproject.toml`).

### Known Limitations

- Some adapters depend on external web services and can change behavior as those services change.
- R-based tools require a local R/Bioconductor environment.
- Large generated libraries and example outputs should be distributed separately from the source repository.
