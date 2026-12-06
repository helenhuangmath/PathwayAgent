# Inputs and command line

## Input formats

The format is detected automatically. Files can be plain text, CSV, TSV or Excel.

| Input | Example | Analysed as |
|---|---|---|
| One gene per line | `Stat1`<br>`Irf7`<br>`Isg15` | Gene list (over-representation) |
| Gene + score | `Stat1,8.0`<br>`Irf7,6.0` | Ranked list |
| DE table | columns `gene`, `log2FoldChange`, `pvalue` | Ranked list; see "How a DE table is ranked" below |
| Several columns under a header row | `TEX_G1,TEX_G2,TEX_G5G6` | One gene list per column |

A header row is recognised by a header word (gene, module, cluster, list, set, up, down) or by column
names built on a shared stem (`TEX_G1`, `TEX_G2`). Check the parsed lists when your headers are
unusual; `id_mapping.tsv` in the output shows what each input gene was mapped to.

### Ranked or unranked?

Whether the list carries scores decides which tools can run:

- **Unranked list**: over-representation tools only. The rank-based tools are skipped.
- **Ranked, genome-wide (at least 1,000 genes)**: GSEA (`local_gsea`, `fgsea`) and rank tests
  (`local_rank`, `local_mhg`, `gprofiler_ordered`). The over-representation tools are skipped with
  the reason in their status: the whole table is not a selected gene list. Supply the selected
  genes as a list to run them.
- **Ranked, short** (for example a module with its Wald statistics): GSEA is skipped and the ordered
  test (`local_mhg`) is used instead.

Higher scores mean stronger positive regulation.

### How a DE table is ranked

The gene column is the one whose header is a gene word (gene, symbol, gene_name, id, ...); without
such a header it is the first non-numeric column. The score is the first of these that the table
allows:

1. a statistic column (`stat`, `t`, `wald`, `statistic`, `score`, `maxWaldStat`);
2. sign(fold change) × −log10(raw P), from `log2FoldChange` / `logFC` / `avg_log2FC` and `pvalue` /
   `p_val` / `P.Value`;
3. sign(fold change) × −log10(adjusted P), from `padj` / `p_val_adj` / `adj.P.Val` / `FDR` /
   `qvalue`, when there is no raw P column;
4. the fold change alone, when there is no P column;
5. −log10(P) without a sign, when there is no fold-change column.

Cases 3 to 5 are reported as a run warning. `summary.txt` states the column used ("Ranked by"). A
two-column file (gene, score) is ranked by its score column. A wider table in which none of these
columns is recognised is rejected with a message that lists its columns; it is not ranked by its
first numeric column. One line of genes separated by commas, tabs, semicolons or spaces is read as
one gene list. A file without genes ends the run with "No genes found in FILE". When none of the input
genes maps to a symbol of the organism, the report is still written (with `id_mapping.tsv`), but the
command ends with an error and exit code 1, because nothing was tested.

## Commands

```
pathwayagent run FILE [FILE ...]   analyse one or more gene-list files
pathwayagent db build | list       build or list the local gene-set library
pathwayagent serve                 start the local web app
pathwayagent tools                 list available tools and presets
```

`python -m pathwayagent ...` is equivalent to the `pathwayagent` command.

### `run`

```bash
pathwayagent run lists.csv --lists TEX_G1 TEX_G2 --preset everything \
    --universe expressed_genes.txt --out results/my_run --title "My modules"
```

| Option | Default | Meaning |
|---|---|---|
| `FILE ...` | required | One or more input files. Multi-column files become one list per column. |
| `--organism` | `auto` | `auto`, `mmusculus` or `hsapiens`. |
| `--preset` | `standard` | `quick`, `standard` or `everything`. See [Tools and presets](tools.md). |
| `--tools` | | Comma-separated tool names. Overrides `--preset`. |
| `--db` | all eight | Comma-separated databases: `GO_BP`, `GO_MF`, `GO_CC`, `KEGG`, `REACTOME`, `WIKIPATHWAYS`, `HALLMARK`, `DISGENET`. |
| `--lists` | every list | Analyse only these list names from a multi-column file. |
| `--universe` | all protein-coding genes of the organism | File with the background genes. Recommended. Not every tool applies it: see [Tools and presets](tools.md#background). |
| `--profile` | | Project profile YAML: `genes_of_interest` (marked in `key_genes.tsv` and figure 05), `pathways_of_interest` (substrings; matching terms get `pathway_of_interest` in `consensus_terms.tsv` and are listed in `summary.txt` and the report) and `background`, a free-text note about the experiment that is printed in the summary and the report. The note is not a gene universe. |
| `--out` | `results/<timestamp>` | Output directory. Use a fresh one per run. |
| `--min-size`, `--max-size` | `10`, `500` | Gene-set size bounds. |
| `--alpha` | `0.05` | Adjusted P threshold. |
| `--deadline` | `60` | Time budget in seconds for the tool stage. Tools still running are marked as timed out. |
| `--local-only` | off | Never send genes to external services. |
| `--metascape` | | `PATH` or `LIST=PATH`: Metascape result package(s) to include. See [Metascape](tools.md#metascape). |
| `--title` | `PathwayAgent run` | Report title. |
| `--print-summary` | off | Print `summary.txt` when the run ends. |

### `db`

```bash
pathwayagent db build                        # mouse and human
pathwayagent db build --organism mmusculus   # one organism
pathwayagent db build --force                # re-download the sources
pathwayagent db list                         # what is built, with set counts
```

The build also computes the term-landscape maps (needs scikit-learn) and, when R is available,
caches the org.db GO annotation used by `clusterprofiler_go`.

### `serve`

```bash
pathwayagent serve --port 8765 --host 127.0.0.1 --no-browser
```

See [Web app and REST API](webapp.md).

## Where files go

| Variable | Purpose |
|---|---|
| `PATHWAYAGENT_LIBRARY` | Folder holding the built gene-set library. |
| `PATHWAYAGENT_RESULTS` | Default parent folder of run outputs. |
| `PATHWAYAGENT_DATA` | Parent of `library/` and `results/`, when both live together. |
| `PATHWAYAGENT_CACHE` | SQLite cache of web-service responses. |
| `PATHWAYAGENT_RSCRIPT` | Path to `Rscript` (default `/usr/local/bin/Rscript`). |
| `PATHWAYAGENT_R_WORKERS` | Number of R processes that run the R tools in parallel (default: the available CPUs, from 2 to 4; each uses about 1 GB). |
| `MPLCONFIGDIR` | Matplotlib cache folder; set it on servers where the default is not writable. |

Without these, the library and results go to `library/` and `results/` inside the repository (both
ignored by Git), or to a `large_data/` folder beside the repository when one exists. See
[Installation](INSTALL.md) for details.
