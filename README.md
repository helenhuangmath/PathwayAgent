# PathwayAgent: AI-Assisted Pathway Analysis and Interpretation

Pathway enrichment analysis is essential for interpreting large-scale genomic data and uncovering biological processes and molecular mechanisms underlying cellular phenotypes. However, different analytical methods and pathway databases can produce variable results, making comprehensive and reliable biological interpretation challenging.

**PathwayAgent** is an integrated computational framework designed to streamline pathway enrichment analysis of gene lists, ranked gene lists, and differential expression tables for human and mouse datasets. It supports parallel execution of up to 14 established enrichment tools, including local enrichment engines, Enrichr, g:Profiler, Reactome, STRING, clusterProfiler, fgsea, and Metascape.

By systematically comparing and integrating results across multiple tools and pathway databases, PathwayAgent identifies robust biological themes, key contributing genes, and complementary functional signatures while generating publication-ready visualizations.

PathwayAgent supports two flexible modes: **standard analysis**, which executes established enrichment workflows without AI dependencies, and **AI-assisted analysis**, which leverages AI agents to facilitate workflow execution, result interpretation, and biological exploration. This unified framework enhances the comprehensiveness, reliability, reproducibility, and accessibility of pathway enrichment analysis.

- **Website and documentation:** <https://helenhuangmath.github.io/PathwayAgent/> (introduction, installation,
  tutorial, user guide and Python API)
- **Web app:** <https://helenhuangmath.github.io/PathwayAgent/launch/> opens PathwayAgent in your browser. The
  app runs on your own computer; start it by double-clicking `PathwayAgent.command` (macOS) or with
  `python -m pathwayagent serve`.
- **Version:** 1.1.0 (changes in `CHANGELOG.md`). Latest published release:
  [v1.1.0](https://github.com/helenhuangmath/PathwayAgent/releases/tag/v1.1.0), with installable
  packages, a worked example, and checksums attached.

A worked example on real data (three CD8 T cell gene modules, with Metascape) is in `TUTORIAL.md`.
A human example that uses every tool (200 acute myeloid leukaemia genes) is in
`docs/examples/test_AML_200genes/tutorial_aml.md`.

## Installation

Clone the repository from GitHub, then install it into a virtual environment:

```bash
git clone https://github.com/helenhuangmath/PathwayAgent.git
cd PathwayAgent
python -m venv .venv
.venv/bin/pip install -e ".[dev,landscape]"      # the landscape extra adds scikit-learn (term-landscape maps)
.venv/bin/python -m pathwayagent db build        # gene-set library, term maps, R GO cache (~5 min)
```

R tools use `/usr/local/bin/Rscript` (arm64 R 4.3 with clusterProfiler, fgsea, ReactomePA, org.Mm/Hs.eg.db).
To use a different R, set `PATHWAYAGENT_RSCRIPT`. R is probed once per run: every R tool needs jsonlite,
clusterProfiler and fgsea; `reactomepa` also needs ReactomePA and the org database, `clusterprofiler_go` the
org database and GO.db. When Rscript or a package is missing, the tool is reported as
`skipped: R package X missing` and the run goes on. The R tools run in up to 4 R processes at once
(`PATHWAYAGENT_R_WORKERS` sets the number). Tested with R 4.3.3 and Bioconductor 3.18 (clusterProfiler 4.10,
fgsea 1.28, ReactomePA 1.46); with ggplot2 4.x, ggtree must be 4.0 or later.

Generated state stays out of the source tree. If a `large_data/` folder exists beside the repository folder,
the library and results are written there (`large_data/library/`, `large_data/results/`); otherwise they go to
`library/` and `results/` inside the repository, which Git ignores. Environment variables override both:

```bash
export PATHWAYAGENT_DATA=/path/to/large_data
export PATHWAYAGENT_LIBRARY=/path/to/pathwayagent-library
export PATHWAYAGENT_RESULTS=/path/to/pathwayagent-results
export MPLCONFIGDIR=/tmp/pathwayagent-matplotlib
```

See `docs/INSTALL.md` for a reproducible install checklist.

## Run

```bash
# command line: one or more files; multi-column files are split into one list per column
.venv/bin/python -m pathwayagent run testing/gene_lists/genels_ex_module123.txt --out results/modules
.venv/bin/python -m pathwayagent run de_table.csv --universe expressed_genes.txt --preset everything
.venv/bin/python -m pathwayagent run genes.txt --local-only          # nothing is sent to web services
.venv/bin/python -m pathwayagent run lists.csv --lists TEX_G1 TEX_G2   # only some columns of a multi-column file
.venv/bin/python -m pathwayagent run lists.csv --metascape metascape_all.zip   # add a Metascape result as a tool
.venv/bin/python -m pathwayagent tools                               # list tools and presets

# local web app (http://127.0.0.1:8765) and REST API; on macOS, double-clicking PathwayAgent.command does the same
.venv/bin/python -m pathwayagent serve      # the page has an "Or load test data" menu with bundled example lists

# REST API example
curl -X POST localhost:8765/api/v1/jobs -H 'Content-Type: application/json' \
     -d '{"text":"Fos\nJun\nEgr1\nNr4a1","preset":"standard"}'
curl localhost:8765/api/v1/jobs/<job_id>

```

Input format is detected automatically:

- one gene per line: gene list (ORA);
- gene + score: ranked list;
- DE table: one ranked list. The score is the first of these that the table allows: a statistic column
  (`stat`, `t`, `wald`, `statistic`, `score`); sign(fold change) × −log10(raw P); sign(fold change) ×
  −log10(adjusted P) when there is no raw P column; the fold change alone; −log10(P) without a sign.
  The last three are reported as a run warning, and `summary.txt` states the column used ("Ranked by").
  The gene column is found by its header (gene, symbol, ...) or is the first non-numeric column. A table
  with several numeric columns and none of the recognised names is rejected with a message that lists
  its columns, instead of being ranked by its first numeric column;
- several columns under a header row: one list per column. The header row is recognised by a header word
  (gene, module, cluster, list, set, up, down) or by column names built on a shared stem (`TEX_G1`, `TEX_G2`).

A GSEA-type test needs a genome-wide ranking (≥1000 genes). For shorter ranked lists, such as a module
with its Wald statistics, the ordered test (mHG) is used instead. For a genome-wide ranked table the
over-representation tools are skipped (status `skipped`, with the reason): the whole table is not a
selected gene list. To run them, supply the selected genes as a list.

## Python API and small example

See [the Python API reference](docs/PYTHON_API.md) for request parameters, return values,
progress callbacks, and failure handling. A [small interferon example](docs/WORKED_EXAMPLE.md)
is included in both the wheel and source distribution:

```bash
python -m pathwayagent.examples.interferon --out results/interferon
```

Build the mouse database first using the [installation](#installation) steps above. The example runs locally without R or web services.
Download versioned packages from [GitHub Releases](https://github.com/helenhuangmath/PathwayAgent/releases).

## What it produces

Every gene list gets a consensus table, themes, key genes and nine publication-ready figures. The two
below come from the tutorial run (module `TEX_G1` of exhausted CD8 T cells, eight tools plus Metascape).

![Consensus pathways by theme](docs/figures/TEX_G1_01_consensus_bar.png)

*Figure 01. Top consensus terms, grouped into themes (T1–T10). Bar length is the 0–100 consensus score,
opacity is the evidence tier, and the label is the number of hit genes.*

![Evidence per tool](docs/figures/TEX_G1_03_evidence_bubble.png)

*Figure 03. The same terms, one column per tool. Bubble size and colour give −log10 adjusted P; a grey dot
means tested but not significant; a dash means the tool does not cover that database. Complement and
interferon γ response are Hallmark sets, so only Local ORA and Enrichr can see them.*

**Key genes × themes**

![Key genes](docs/figures/TEX_G1_06_gene_theme_heatmap.png)

*Figure 06. Key genes by theme. Casp3 spans interferon, complement and IL-2/STAT5. Aurkb and Mad2l1 drive the mitotic themes.*

**Agreement between tools**

![Tool overlap](docs/figures/TEX_G1_07_tool_overlap.png)

*Figure 07. Jaccard overlap between each tool's significant terms. No pair exceeds about 0.33, which is why a cross-tool consensus is needed.*

More figures, with explanations, are in `TUTORIAL.md`. The images in `docs/figures/` are 300-dpi renders;
every run writes a vector PDF beside each figure.

### A human example: 200 acute myeloid leukaemia genes

A second worked example runs a human gene list through every tool: 200 genes drawn from a curated
pool of acute myeloid leukaemia (AML) genes. The list is a positive control, so the expected themes
are known, and they come out on top. The figures below are from the plain-list run (eight
over-representation tools).

![AML consensus terms by theme](docs/examples/test_AML_200genes/figures/list_01_consensus_bar.png)

*Figure 01. FLT3 signalling, the KEGG and WikiPathways AML pathways and myeloid differentiation lead
the consensus. The lower themes are DisGeNET disease terms.*

**Evidence per tool**

![AML evidence per tool](docs/examples/test_AML_200genes/figures/list_03_evidence_bubble.png)

*Figure 03. Reactome terms are supported by six tools, KEGG and WikiPathways terms by four, and DisGeNET terms by the two tools that cover that database.*

**Enrichment map of themes**

![AML theme network](docs/examples/test_AML_200genes/figures/list_02_theme_network.png)

*Figure 02. Terms within each theme are linked by shared hit genes.*

**Key genes**

![AML key genes](docs/examples/test_AML_200genes/figures/list_05_key_gene_bubble.png)

*Figure 05. `RUNX1`, `CDKN2A`, `BCL2`, `CD34` and `FLT3` carry the most themes. The `^` marks genes of interest given in the project profile.*

**Term landscape (GO biological process)**

![AML term landscape](docs/examples/test_AML_200genes/figures/list_08_landscape_GO_BP.png)

*Figure 08. Significant GO terms appear on a fixed map of all terms.*

The same genes were also run as a scored list and as a genome-wide ranked table, which brings in the
rank-based tools. The table is simulated: the 200 genes were shifted upwards among all protein-coding
genes.

**Ranked table: evidence per tool**

![AML ranked evidence](docs/examples/test_AML_200genes/figures/ranked_03_evidence_bubble.png)

*GSEA (`local_gsea`, `fgsea`), the rank-sum test and the two ordered tests agree on the leukaemia pathways.*

**Ranked table: fgsea**

![AML fgsea](docs/examples/test_AML_200genes/figures/ranked_tool_fgsea_dotplot.png)

*The top terms from fgsea.*

The commands, the inputs and three single-file HTML reports are in
[`docs/examples/test_AML_200genes/`](docs/examples/test_AML_200genes/tutorial_aml.md).

PathwayAgent is research software. The core package is usable, tested offline, and documented,
but the public repository should keep generated libraries, result folders, and local virtual environments
out of Git.

## Tools

| family | tools |
|---|---|
| Over-representation (Fisher / hypergeometric) | `local_ora`, `enrichr`, `gprofiler`, `reactome`, `string`, `clusterprofiler` (same gene sets as the local engine), `clusterprofiler_go` (org.db GO), `reactomepa`, `metascape` (imported result or MSBio) |
| Pre-ranked GSEA | `local_gsea` (blitzGSEA), `fgsea` |
| Rank tests | `local_mhg`, `gprofiler_ordered`, `local_rank` (Wilcoxon) |

Background: without `--universe`, the local and R tools test against all protein-coding genes of the
organism's reference genome annotation (MGI for mouse, HGNC for human); the web services keep their own
default. With `--universe`, the local tools, `gprofiler`, `gprofiler_ordered`, `enrichr` (through
Enrichr's background endpoint), `string`, `clusterprofiler`, `clusterprofiler_go`, `reactomepa` and `fgsea`
test against the genes you supply. `reactome` and an imported `metascape` result do not: they use their
own background. When a background is
given, the run warns which of these tools ran, and `summary.txt`, `methods.txt` and the report say so.
g:Profiler returns adjusted P only, so its raw-P column is empty.

Presets:

- `quick`: local engine only, a few seconds;
- `standard`: local + Enrichr, g:Profiler, Reactome, STRING, clusterProfiler, fgsea;
- `everything`: all of the above, plus `metascape` when a result is available.

Metascape has no public API. Analyse the lists at metascape.org, download "All in One Zip File" and pass
it with `--metascape PATH` (zip or unpacked folder; `LIST=PATH` for one package per list; a multi-list
package serves every list it contains by name). Without a package the tool is skipped, unless
`PATHWAYAGENT_MSBIO` points at an MSBio installation whose Docker container is running (this path has
not been tested). Only the ontologies present in the package count as covered by Metascape.

Not yet implemented (they are listed in the tool output): WebGestalt (R package not installed), DAVID
(needs registration), GREAT (needs BED input).

## Outputs (`results/<run>/`)

- `report.html`: interactive report with one tab per list, sortable tables, a network you can hover, and a link to the PDF of every figure.
- `summary.txt` · `methods.txt` (a methods paragraph with versions and citations) · `manifest.json` (parameters, versions, timings).
- `<list>/consensus_terms.tsv`, `themes.tsv`, `key_genes.tsv`, `results.xlsx`, `tools/<tool>.tsv`, `theme_network.cyjs` (opens in Cytoscape).
- `<list>/figures/*.pdf` (vector, Arial 9–10 pt or the first installed substitute such as Liberation Sans, NPG colours) plus a 220-dpi `.png` preview of each (examples in `docs/figures/`):
  - `01` consensus terms grouped by theme
  - `02` enrichment map of themes
  - `03` term × tool evidence bubbles
  - `04` theme × tool squares
  - `05` key-gene bubbles
  - `06` clustered gene × theme heatmap
  - `07` tool agreement
  - `08` term landscape (each map cluster keeps its number, colour and marker in every run)
  - `09` Metascape clusters against consensus themes (when `metascape` ran)
  - `tools/` dot plot and enrichment map for each tool

## Consensus in one paragraph

Terms are matched across tools by ID (GO, KEGG, Reactome, WikiPathways) or by normalised name. A tool
counts only for terms in databases it covers. The score (0–100) combines four parts, balanced across
method families: median significance (40%), fraction of eligible tools reporting the term as
significant (30%), effect-size percentile (15%) and direction consistency (15%). It is then penalised
for very large or very general terms. A term needs support from ≥2 tools to reach tier SUPPORTED, and
from ≥2 method families (when more than one ran) to reach ROBUST. clusterProfiler in shared-library
mode reproduces `local_ora` exactly (tested), so it is reported but counted only once. Terms are grouped
into themes by kappa similarity of their hit genes. Key genes are scored by their weighted membership
in ROBUST/SUPPORTED themes. A theme is marked `fragile` in `themes.tsv` when its best locally tested
term would lose significance if the list held any one hit gene fewer; this is a property of the term,
so no single gene is named as its driver.

## Example results

The tutorial run can be reproduced with the command in `TUTORIAL.md`: lists `TEX_G1`, `TEX_G2` and
`TEX_G5G6` of `testing/tcell_modules/Cl113_C1toG6_v1.csv`, preset `everything`, with the Metascape tables in
`testing/metascape_reference/`. Generated results are written under `large_data/results/` (or `results/`)
by default, or under `PATHWAYAGENT_RESULTS` when that environment variable is set. For a mature public repository, large example
outputs should be attached to releases rather than committed to Git.

## Tests

Test code and example inputs are grouped under `testing/`.
See [testing/README.md](https://github.com/helenhuangmath/PathwayAgent/blob/main/testing/README.md) for the folder guide; the active Python tests are in `testing/unit/`, `testing/validation/`, and `testing/live/`.

```bash
.venv/bin/python -m pytest -m "not live"      # offline: statistics, consensus, planted signal, null calibration, R agreement
.venv/bin/python -m pytest -m live            # external services, server round trip, all Example files end to end
```

## Repository maintenance

- `library/`, `results/`, `large_data/`, `.venv/`, caches and build products are ignored by Git. During
  development the repository lives in `PathwayAgent/github_repo/` with the large library, results and build
  files in the sibling `PathwayAgent/large_data/`.
- CI runs linting, package build checks and the offline test suite.
- The documentation site is built from `docs/` with MkDocs (`mkdocs.yml`) and deployed to GitHub Pages by
  `.github/workflows/docs.yml`. Preview it locally with `pip install -e ".[docs]"` and `mkdocs serve`.
  The homepage uses `README.md`, and the tutorial and changelog use their root Markdown files.
- `CHANGELOG.md` and `docs/RELEASING.md` describe published changes and release procedures.

## Citation

If PathwayAgent contributes to a publication, please cite it (see `CITATION.cff`):

> Huang H. PathwayAgent: AI-Assisted Pathway Analysis and Interpretation. Version 1.1.0, 2026.

`methods.txt` in every run folder gives a ready-made methods paragraph with the versions and citations of the
underlying tools and databases.

## License and contact

PathwayAgent is released under the MIT License (see `LICENSE`).

Author and maintainer: Hua Huang, University of Pennsylvania.
Contact: helenhuang.math@gmail.com. Please use [GitHub issues](https://github.com/helenhuangmath/PathwayAgent/issues) for bugs and feature requests.
