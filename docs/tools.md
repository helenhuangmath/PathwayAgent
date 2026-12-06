# Tools and presets

`pathwayagent tools` prints this list for your installation.

## Tools

Each tool belongs to a method family. The consensus counts families as well as tools, so eight
over-representation tools do not count as eight independent votes.

### Over-representation (Fisher / hypergeometric)

| Tool | Runs | Databases |
|---|---|---|
| `local_ora` | local | GO BP/MF/CC, KEGG, Reactome, WikiPathways, Hallmark, DisGeNET |
| `enrichr` | web | GO BP/MF/CC, KEGG, Reactome, WikiPathways, Hallmark, DisGeNET |
| `gprofiler` | web | GO BP/MF/CC, KEGG, Reactome, WikiPathways |
| `reactome` | web | Reactome |
| `string` | web | GO BP/MF/CC, KEGG, Reactome, WikiPathways |
| `clusterprofiler` | local, R | same gene sets as `local_ora` |
| `clusterprofiler_go` | local, R | GO BP/MF/CC from org.db |
| `reactomepa` | local, R | Reactome |
| `metascape` | imported result | the ontologies present in the package |

`clusterprofiler` in shared-library mode reproduces `local_ora` exactly (this is tested), so it is
reported as a cross-check and counted once.

On a genome-wide ranked table (at least 1,000 ranked genes) these tools are skipped, with the reason in
their status: the whole table is not a selected gene list. `metascape` is the exception, because its
result was computed outside PathwayAgent on the list you gave it.

### Pre-ranked GSEA

| Tool | Runs | Databases |
|---|---|---|
| `local_gsea` (blitzGSEA) | local | GO BP/MF/CC, KEGG, Reactome, WikiPathways, Hallmark |
| `fgsea` (fgseaMultilevel) | local, R | GO BP/MF/CC, KEGG, Reactome, WikiPathways, Hallmark |

These need a genome-wide ranking of at least 1,000 genes. `local_gsea` runs blitzGSEA in a single
process with a fixed seed, so a repeated run gives the same result (two runs agreed to rounding error,
below 1e-13 in NES). The sets of all selected databases are scored in one blitzGSEA call, so a
single null model covers every tested set size; adjusted P values are computed within each database.

### Rank tests

| Tool | Runs | Databases |
|---|---|---|
| `local_mhg` (minimum hypergeometric, ordered) | local | all eight |
| `local_rank` (Wilcoxon rank-sum) | local | all eight |
| `gprofiler_ordered` (g:Profiler ordered query) | web | GO BP/MF/CC, KEGG, Reactome, WikiPathways |

These need scores. Unranked lists skip them.

## Presets

| Preset | Tools | Typical time |
|---|---|---|
| `quick` | `local_ora`, `local_mhg`, `local_gsea`, `local_rank` | a few seconds |
| `standard` (default) | `quick` + `enrichr`, `gprofiler`, `reactome`, `string`, `clusterprofiler`, `fgsea` | |
| `everything` | `standard` + `gprofiler_ordered`, `clusterprofiler_go`, `reactomepa`, and `metascape` when a result is supplied | about 150 s for three lists in the tutorial |

Choose individual tools with `--tools local_ora,enrichr,gprofiler`. With `--local-only`, tools that
send genes to a web service are skipped whatever the preset.

A tool that cannot run (no scores, no R, service unavailable, deadline reached) is reported with
status `skipped`, `error` or `timeout`, and the run continues with the others.

## Background

Without `--universe` the background is all protein-coding genes of the organism's reference genome
annotation: MGI markers of feature type "protein coding gene" for mouse (GRCm39), HGNC genes "with
protein product" for human (GRCh38). Immunoglobulin and T cell receptor gene segments count as
protein-coding, as in the Ensembl/GENCODE class; so do human complex-locus genes and
the mouse "polymorphic pseudogenes" (Mx1, Mx2, Oas1b, ...). The local tools, `clusterprofiler`,
`clusterprofiler_go`, `reactomepa` and `fgsea` use this default. List genes that are not protein-coding
(lncRNA, miRNA, pseudogenes) are then not tested by these tools, and the run says how many. The web
services keep their own default: `gprofiler` its annotated genes, `enrichr` the genes of the chosen
library, `string` the whole STRING proteome. As before, each database is tested against the background
genes it annotates. A library whose gene table has no feature types falls back to all genes annotated
in the selected databases.

`--universe` (API: `universe`) gives the background genes. Not every tool can apply it.

| Applies the user background | Uses its own background |
|---|---|
| `local_ora`, `local_mhg`, `local_rank`, `local_gsea`, `gprofiler`, `gprofiler_ordered`, `enrichr`, `string`, `clusterprofiler`, `clusterprofiler_go`, `reactomepa`, `fgsea` | `reactome` (all of Reactome), `metascape` (as run on its site) |

`enrichr` sends the list and the background to Enrichr's background endpoint (speedrichr); for mouse
input the human-symbol libraries receive the human orthologs of both. `string` maps the background to
STRING protein ids and sends them as `background_string_identifiers`. Both test only the list genes that
are in the background, as the local tools do.

When a background is supplied and a tool of the right-hand column ran, the run prints a warning that
names it; the same sentence is in `summary.txt`, the HTML report and `methods.txt`, and
`manifest.json` lists the tools under `universe.not_applied_by`. The P values of those tools then do
not reflect your background.

g:Profiler returns adjusted P values only. Its `pval` column is therefore empty and its terms are
ranked by adjusted P.

## Metascape

Metascape has no public API, so its result is imported:

1. Analyse the lists at [metascape.org](https://metascape.org).
2. On the report page choose **All in One Zip File**.
3. Pass the zip, or the unpacked folder, with `--metascape PATH`.

A multi-list package serves every list it contains, matched by list name. For one package per list
use `--metascape TEX_G1=g1.zip TEX_G2=g2.zip`. Only the ontologies present in the package count as
covered by Metascape. Without a package the tool is skipped, unless `PATHWAYAGENT_MSBIO` points at
an MSBio installation whose Docker container is running (this path has not been tested).

The [tutorial](tutorial.md#6-adding-metascape) shows how Metascape compares with the other tools.

## Not yet implemented

| Tool | Reason |
|---|---|
| WebGestalt | needs the WebGestaltR package |
| DAVID | web service requires registration |
| GREAT | needs genomic regions (BED) as input |
