# Tutorial: 200 acute myeloid leukaemia genes through every PathwayAgent tool

This tutorial takes one human gene list and runs it through PathwayAgent in every way the tool offers:
as a plain list, as a scored list, as a genome-wide ranked table, with your own background, from
Python and through the REST API. All 13 tools that can run without a Metascape download are used.

The gene list is a positive control. It holds 200 genes known from the literature to matter in acute
myeloid leukaemia (AML), so the right answer is known in advance: leukaemia, FLT3 and cytokine
signalling, and myeloid differentiation should come out on top. They do.

Everything was run with PathwayAgent 1.1.0 on 2026-12-05 (4 CPUs, R 4.5, MSigDB 2026.2.Hs).

## What is in this folder

| Path | What it is |
|---|---|
| `inputs/aml_200genes.txt` | The gene list: 200 human symbols, one per line |
| `inputs/aml_gene_pool.tsv` | The 322-gene pool the list was drawn from, with the category of each gene |
| `inputs/aml_200genes_scored.csv` | The same 200 genes with a score (simulated, see below) |
| `inputs/aml_simulated_de_table.csv` | A genome-wide differential-expression table (simulated) |
| `inputs/aml_background.txt` | A background of 12,000 "detected" genes (simulated) |
| `inputs/aml_profile.yaml` | Project profile: genes and pathways of interest, and a note |
| `make_inputs.py` | Builds every file in `inputs/` except the profile |
| `run_python_api.py` | The Python API example of step 7 |
| `report_gene_list.html` | Report of step 2 (plain list, all tools). Open it in a browser |
| `report_scored_list.html` | Report of step 4 (scored list) |
| `report_ranked_table.html` | Report of step 5 (genome-wide table) |
| `summary_gene_list.txt` | Text summary of step 2 |
| `figures/` | The figures shown on this page |

The three reports are single files: the figures are embedded at half size and the links to the
per-run tables and PDFs were removed. A run of your own writes the full result folder (step 3).

## 1. The gene list

The pool has 322 genes in five categories, written by hand from the AML literature:

| Category | Genes in the pool | Drawn | Examples |
|---|---|---|---|
| Recurrent mutation | 68 | 42 | `FLT3`, `IDH1`, `RUNX1`, `NRAS`, `U2AF1` |
| Fusion partner | 42 | 30 | `PML`, `RARA`, `RUNX1T1`, `NUP98`, `MECOM` |
| Transcription program | 55 | 27 | `MEIS1`, `HOXA5`, `GATA1`, `MYB`, `CEBPB` |
| Stem-cell or surface marker | 59 | 38 | `CD34`, `CD33`, `MPO`, `IL3RA`, `CLEC12A` |
| Signalling or drug target | 98 | 63 | `BCL2`, `AKT1`, `STAT5A`, `CDK6`, `PIM1` |

`make_inputs.py` checks every symbol against HGNC and draws 200 genes at random with a fixed seed, so
the list is the same on every machine:

```bash
python -m pathwayagent db build --organism hsapiens     # once; a few minutes
python make_inputs.py
```

Three of the input files are simulated, because a curated gene list has no measurements:

- **Score** (`aml_200genes_scored.csv`): a category weight (4 for recurrent mutations down to 1.5 for
  drug targets) plus random noise. The top of the list is therefore rich in driver genes.
- **Genome-wide table** (`aml_simulated_de_table.csv`): all 19,804 human protein-coding genes with a
  random z-score; the 200 AML genes are shifted up by 2.5. Columns: `gene`, `log2FoldChange`, `pvalue`,
  `padj`.
- **Background** (`aml_background.txt`): the 200 genes plus 11,800 random protein-coding genes.

They are there to exercise the rank-based tools and the background option. They are not data.

## 2. Run the plain list with every tool

```bash
python -m pathwayagent run inputs/aml_200genes.txt \
    --organism hsapiens --preset everything --deadline 300 \
    --profile inputs/aml_profile.yaml \
    --out results/01_gene_list --title "AML: 200 genes, all tools"
```

- `--organism hsapiens` names the organism. `auto` also works; naming it is safer.
- `--preset everything` asks for all 14 tools. `python -m pathwayagent tools` lists them.
- `--deadline 300` gives the tool stage five minutes instead of one. The R tools needed about 30 s here.
- `--profile` marks genes and pathways you care about (step 3). It never changes a P value.

The run took 59 s. All 200 genes mapped to official symbols.

| Tool | Status | Tested | Significant |
|---|---|---|---|
| `local_ora` | ok | 9,053 | 3,300 |
| `enrichr` | ok | 9,522 | 4,060 |
| `gprofiler` | ok | 8,112 | 3,118 |
| `reactome` | ok | 1,134 | 420 |
| `string` | ok | 2,059 | 2,059 |
| `clusterprofiler` | ok | 9,053 | 3,300 |
| `clusterprofiler_go` | ok | 4,538 | 1,434 |
| `reactomepa` | ok | 830 | 227 |
| `local_mhg`, `local_rank`, `local_gsea`, `fgsea`, `gprofiler_ordered` | skipped | | |
| `metascape` | skipped | | |

Significant means adjusted P below 0.05.

- The five rank-based tools were skipped because a plain list has no scores. Steps 4 and 5 run them.
- `metascape` was skipped because Metascape has no API. To include it, analyse the list at
  metascape.org, download "All in One Zip File" and add `--metascape PATH`. It was not run here.
- `clusterprofiler` repeats `local_ora` on the same gene sets and gets the same 3,300 terms. It is a
  cross-check and counts once.
- `string` returns only its enriched terms, so tested equals significant.
- More than a third of all tested terms are significant. That is normal for a hand-picked list of
  famous genes: they are annotated in thousands of gene sets. A list from an experiment gives far fewer.

## 3. Read the result

Open `report_gene_list.html`. A run of your own writes this folder:

| File | Content |
|---|---|
| `report.html` | Interactive report: sortable tables, figures, theme network |
| `summary.txt`, `methods.txt`, `manifest.json` | Text summary, methods paragraph with citations, run record |
| `aml_200genes/consensus_terms.tsv` | Every ROBUST, SUPPORTED and SINGLE-TOOL term (6,331 here) |
| `aml_200genes/themes.tsv`, `key_genes.tsv` | Terms grouped into themes; genes ranked by the themes they carry |
| `aml_200genes/tool_status.tsv`, `tools/<tool>.tsv` | What each tool did and returned |
| `aml_200genes/results.xlsx` | The tables above in one workbook |
| `aml_200genes/figures/*.pdf` | Vector figures, each with a PNG preview |

### Consensus terms

Terms are matched across tools and scored from 0 to 100. Here 2,699 terms are ROBUST, 1,930 SUPPORTED
and 1,702 SINGLE-TOOL. Only over-representation tools ran, so ROBUST means agreement between
implementations and databases of one kind of test.

![Consensus terms by theme](figures/list_01_consensus_bar.png)

*Figure 01. Top consensus terms, up to four per theme. Bar length is the consensus score and the number is
the count of hit genes.*

The best pathway terms are the expected ones:

| Term | Database | Tools | Best adjusted P |
|---|---|---|---|
| Signaling by FLT3 ITD and TKD mutants | Reactome | 6 of 6 | 8.1 × 10⁻¹³ |
| FLT3 signaling in disease | Reactome | 6 of 6 | 1.6 × 10⁻¹³ |
| Acute myeloid leukemia | WikiPathways | 4 of 4 | 1.2 × 10⁻²⁸ |
| Acute myeloid leukemia | KEGG | 4 of 4 | 2.6 × 10⁻²⁷ |
| Signaling by CSF3 (G-CSF) | Reactome | 6 of 6 | 3.5 × 10⁻¹³ |
| IL3 signaling | WikiPathways | 4 of 4 | 2.3 × 10⁻¹⁸ |
| Transcriptional misregulation in cancer | KEGG | 4 of 4 | 4.4 × 10⁻³⁵ |
| Regulation of myeloid cell differentiation | GO BP | 5 of 5 | 2.0 × 10⁻¹⁴ |

"Tools" counts only the tools that cover the database of the term.

![Evidence per tool](figures/list_03_evidence_bubble.png)

*Figure 03. The same terms, one column per tool. A dash means the tool does not cover that database.*

Disease terms from DisGeNET fill more than half of the ROBUST tier (1,425 of 2,699), and only
`local_ora` and `enrichr` cover that database, so each of those terms rests on two tools. For a view
of pathways only, leave the database out:

```bash
python -m pathwayagent run inputs/aml_200genes.txt --organism hsapiens \
    --db GO_BP,GO_MF,GO_CC,KEGG,REACTOME,WIKIPATHWAYS,HALLMARK --out results/no_disgenet
```

This variant is shown for reference; it was not run for this tutorial.

### Themes

Terms that share hit genes are grouped into themes. The run gives 46 themes; the first six are:

| Theme | Terms | Databases | Core genes |
|---|---|---|---|
| Signaling by FLT3 ITD and TKD mutants | 15 | KEGG, Reactome, WikiPathways | `STAT5B`, `STAT5A`, `PTPN11`, `GAB2`, `JAK1` |
| Acute myeloid leukemia | 8 | DisGeNET, KEGG, WikiPathways | `BRAF`, `KRAS`, `RAF1`, `MAPK1`, `NRAS` |
| Congenital neutropenia | 4 | DisGeNET, WikiPathways | `CD34`, `CSF3`, `CXCR4`, `GATA2`, `BCL2` |
| Negative regulation of leukocyte cell-cell adhesion | 4 | DisGeNET, GO BP | `CD274`, `CDKN2A`, `CTLA4`, `HAVCR2`, `IDO1` |
| Regulation of myeloid cell differentiation | 3 | GO BP, Reactome | `GATA2`, `RARA`, `RUNX1`, `TAL1`, `CEBPB` |
| Adenoid cystic carcinoma | 2 | DisGeNET, WikiPathways | `BCORL1`, `CREBBP`, `KAT6A`, `KDM6A`, `MYB` |

The last one is a reminder to read themes critically. Chromatin regulators such as `CREBBP` and
`KDM6A` are mutated in many cancers, so a gene set for another cancer can score well.

| Theme network | Themes by tool |
|---|---|
| ![Theme network](figures/list_02_theme_network.png) | ![Themes by tool](figures/list_04_theme_tool.png) |

*Figures 02 and 04. Left: how the terms inside each theme overlap (12 of the 46 themes). Right: how many significant
terms each tool gives to each theme.*

### Key genes

`key_genes.tsv` ranks genes by the themes they carry. The top ten are `RUNX1`, `CDKN2A`, `BCL2`,
`CD34`, `FLT3`, `NRAS`, `AKT1`, `KRAS`, `KMT2A` and `TERT`.

| Key genes | Genes by theme |
|---|---|
| ![Key genes](figures/list_05_key_gene_bubble.png) | ![Genes by theme](figures/list_06_gene_theme_heatmap.png) |

*Figures 05 and 06. Left: the key genes, with the genes of interest from the profile marked. Right:
which gene belongs to which theme.*

### The profile

`inputs/aml_profile.yaml` holds three things:

```yaml
background: >
  200 genes drawn at random from a hand-curated pool of 322 genes tied to acute myeloid leukaemia ...
genes_of_interest: [FLT3, NPM1, DNMT3A, IDH1, IDH2, TP53, RUNX1, CEBPA, KIT, KMT2A, HOXA9, MEIS1, BCL2, CD33]
pathways_of_interest: ["myeloid leukemia", "hematopoie", "transcriptional misregulation", "apoptosis"]
```

- `background` is a free-text note. It is printed in the summary and the report. It is not a gene
  background; that is `--universe` (step 6).
- `genes_of_interest` are marked in `key_genes.tsv` and figure 05. Seven of the fourteen are in the
  list and became key genes: `RUNX1` (rank 1), `BCL2` (3), `FLT3` (5), `KMT2A` (9), `IDH1` (39), `CD33`
  (57) and `MEIS1` (80). The other seven were not among the 200 genes drawn.
- `pathways_of_interest` are matched by substring. 47 significant consensus terms matched and are
  listed in the summary; they carry `pathway_of_interest = True` in `consensus_terms.tsv`.

### Agreement between tools

| Tool overlap | One tool: g:Profiler |
|---|---|
| ![Tool overlap](figures/list_07_tool_overlap.png) | ![g:Profiler dot plot](figures/list_tool_gprofiler_dotplot.png) |

*Figure 07 and a per-tool figure. Left: Jaccard overlap of the significant terms of each pair of
tools. Right: the top terms of one tool; every tool gets a dot plot and a network in `figures/tools/`.*

![Term landscape, GO biological process](figures/list_08_landscape_GO_BP.png)

*Figure 08. The significant GO biological process terms on a fixed map of all terms. Each cluster
keeps its number, colour and marker in every run, so maps of different lists can be compared.*

## 4. A scored list: the ordered tests

A file with two columns, gene and score, is read as a ranked list:

```bash
python -m pathwayagent run inputs/aml_200genes_scored.csv \
    --organism hsapiens --preset everything --deadline 300 \
    --out results/02_scored_list --title "AML: 200 genes with a priority score"
```

The eight over-representation tools ran as before. Two rank-based tools were added:

| Tool | Status | Tested | Significant |
|---|---|---|---|
| `local_mhg` | ok | 9,053 | 3,596 |
| `gprofiler_ordered` | ok | 8,112 | 4,551 |
| `local_gsea`, `local_rank`, `fgsea` | skipped: the list covers 200 genes, they need at least 1,000 | | |

`local_mhg` and `gprofiler_ordered` ask whether a gene set is concentrated at the top of the list.
With them a second method family is present, so a ROBUST term now needs support from both families.
The run gives 2,491 ROBUST, 3,025 SUPPORTED and 2,317 SINGLE-TOOL terms in 47 themes. The top theme is
Acute myeloid leukemia (KEGG and WikiPathways, 6 of 6 tools), followed by IL3 signaling.

![Evidence per tool, scored list](figures/scored_03_evidence_bubble.png)

*Figure 03 of the scored list. The two ordered tests appear as extra columns.*

The score is simulated, so read this step as a demonstration of the tools. The run took 58 s.

## 5. A genome-wide table: GSEA

A table with a gene column, a fold change and a P value is read as one ranked list. The score is
sign(fold change) × −log10(P), and `summary.txt` states the column used.

```bash
python -m pathwayagent run inputs/aml_simulated_de_table.csv \
    --organism hsapiens --preset everything --deadline 300 \
    --out results/03_ranked_table --title "AML: simulated genome-wide table"
```

| Tool | Status | Tested | Significant |
|---|---|---|---|
| `local_gsea` | ok | 9,263 | 221 |
| `fgsea` | ok | 9,263 | 272 |
| `local_rank` | ok | 15,627 | 197 |
| `local_mhg` | ok | 15,600 | 854 |
| `gprofiler_ordered` | ok | 19,174 | 3,326 |
| the eight over-representation tools | skipped: a whole table is not a selected gene list | | |

The run took 75 s; `gprofiler_ordered` (51 s) and `local_gsea` (46 s) were the slow tools, which is
why the deadline was raised. The result is 210 ROBUST, 290 SUPPORTED and 3,556 SINGLE-TOOL terms in 75
themes. The top terms, all enriched among the up-regulated genes:

| Term | Database | Tools | Score |
|---|---|---|---|
| Transcriptional misregulation in cancer | KEGG | 5 of 5 | 90.2 |
| Chronic myeloid leukemia | KEGG | 5 of 5 | 74.8 |
| IL3 signaling | WikiPathways | 5 of 5 | 73.2 |
| Apoptosis | Hallmark | 4 of 4 | 72.8 |
| Acute myeloid leukemia | KEGG | 5 of 5 | 70.3 |
| Acute myeloid leukemia | WikiPathways | 5 of 5 | 70.2 |

The table was built by shifting the 200 AML genes upwards, so this result shows that the rank-based
tools recover a planted signal. Scores are lower than in step 2 because each gene set is diluted by
its members outside the 200 genes.

| Evidence per tool | One tool: fgsea |
|---|---|
| ![Evidence per tool, ranked table](figures/ranked_03_evidence_bubble.png) | ![fgsea dot plot](figures/ranked_tool_fgsea_dotplot.png) |

*Figure 03 and the fgsea dot plot of the genome-wide table. DisGeNET terms have dashes under the GSEA
tools and g:Profiler, which do not cover that database.*

To run the over-representation tools on the same experiment, give the selected genes as a list.

## 6. Your own background, local tools only

```bash
python -m pathwayagent run inputs/aml_200genes.txt \
    --organism hsapiens --preset quick --local-only \
    --universe inputs/aml_background.txt \
    --db HALLMARK,KEGG,REACTOME,WIKIPATHWAYS \
    --min-size 15 --max-size 300 --alpha 0.01 \
    --out results/04_local_background --print-summary
```

- `--universe` gives the background genes. Without it the background is all 19,804 human
  protein-coding genes. For real data, pass the genes detected in your experiment.
- `--local-only` sends nothing to a web service. With `--preset quick` only the local engine runs.
- `--db` picks databases; `--min-size`, `--max-size` and `--alpha` set the gene-set size limits and
  the adjusted P threshold.
- `--print-summary` prints `summary.txt` at the end.

The run took 11 s. `local_ora` found 482 significant terms out of 1,277 tested, against the 12,000
background genes. The top terms are Acute myeloid leukemia (KEGG, adjusted P 1.8 × 10⁻²¹, and
WikiPathways), IL3 signaling and Chronic myeloid leukemia. Every term is SINGLE-TOOL, because one tool
cannot form a consensus; the summary says so.

## 7. From Python

`run_python_api.py` runs three tools on three databases in memory, with a progress callback:

```python
from pathwayagent.core.inputs import parse_file
from pathwayagent.core.schema import AnalysisRequest
from pathwayagent.pipeline import run_analysis

request = AnalysisRequest(
    queries=parse_file("inputs/aml_200genes.txt"),
    organism="hsapiens",
    databases=["HALLMARK", "KEGG", "WIKIPATHWAYS"],
    tools=["local_ora", "enrichr", "gprofiler"],
    deadline_s=120,
)
run = run_analysis(request, make_outputs=False)
consensus = run.queries[0].consensus      # a pandas DataFrame
```

```bash
python run_python_api.py inputs/aml_200genes.txt
```

It took 7 s and printed:

```
  local_ora  ok     331 significant
  enrichr    ok     432 significant
  gprofiler  ok     339 significant
background: 19804 genes (protein-coding genes of the human genome annotation (HGNC))
ROBUST         257
SINGLE-TOOL    126
SUPPORTED       85
                            Acute myeloid leukemia WIKIPATHWAYS     ROBUST            99.94
                                     IL3 signaling WIKIPATHWAYS     ROBUST            99.92
                            Acute myeloid leukemia         KEGG     ROBUST            99.89
key genes: ['AKT1', 'MAPK1', 'CREBBP', 'MTOR', 'CCND2', 'CDK4', 'RAF1', 'BCL2L1', 'BCL2', 'HDAC1']
```

## 8. Through the web app and REST API

The server runs on the machine where you start it. On your own Mac or PC, double-clicking
`PathwayAgent.command` (macOS) or `PathwayAgent.bat` (Windows) starts it and opens the form in the
browser. Started on a remote server, it is not at `127.0.0.1` on your laptop until you forward the
port, for example with `ssh -N -L 8765:127.0.0.1:8765 <you>@<server>`.

```bash
python -m pathwayagent serve --port 8765 --no-browser &

curl localhost:8765/api/v1/health
curl -X POST localhost:8765/api/v1/jobs/upload -F file=@inputs/aml_200genes.txt \
     -F 'params={"organism":"hsapiens","preset":"quick","local_only":true,"name":"AML_200"}'
curl localhost:8765/api/v1/jobs/<job_id>
```

The health call answered `{"ok":true,"version":"1.1.0"}`. The upload returned a job id, and the job
reached status `done` after 16 s with 3,300 significant `local_ora` terms, the same number as in
step 2. The job result holds the consensus, themes and key genes as JSON and the address of the
report (`/results/web_<job_id>/report.html`). In a browser, the same server shows a form where you
paste the genes and pick the options.

## What ran and what did not

| Function | Step | Ran |
|---|---|---|
| `db build`, `db list`, `tools` | 1, 2 | yes |
| Over-representation: `local_ora`, `enrichr`, `gprofiler`, `reactome`, `string`, `clusterprofiler`, `clusterprofiler_go`, `reactomepa` | 2 | yes |
| Ordered tests: `local_mhg`, `gprofiler_ordered` | 4, 5 | yes |
| GSEA and rank-sum: `local_gsea`, `fgsea`, `local_rank` | 5 | yes |
| `metascape` | | no: it needs a result downloaded from metascape.org |
| Options `--profile`, `--universe`, `--db`, `--local-only`, `--deadline`, `--alpha`, `--min-size`, `--max-size`, `--print-summary`, `--title` | 2, 6 | yes |
| Options `--lists` (multi-column files) and `--metascape` | | no: see the T cell tutorial (`TUTORIAL.md`) |
| Python API | 7 | yes |
| REST API: `health`, `options`, `jobs/upload`, `jobs/<id>` | 8 | yes |
| Web form in a browser | | no: the run was on a cluster without a browser |

## Limits of this example

- The gene list is curated, not measured. It shows that PathwayAgent finds a known answer; it says
  nothing new about AML.
- The scores, the genome-wide table and the background are simulated.
- Curated genes are heavily annotated, so the number of significant terms is far higher than for a
  list from an experiment.
- Results of the web tools and the exact numbers depend on the database releases of the day.
