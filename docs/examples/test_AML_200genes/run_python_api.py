"""AML tutorial, step 6: the same analysis from Python, in memory (no report written).

    python run_python_api.py inputs/aml_200genes.txt
"""
import sys

from pathwayagent.core.inputs import parse_file
from pathwayagent.core.schema import AnalysisRequest
from pathwayagent.pipeline import run_analysis

queries = parse_file(sys.argv[1])
request = AnalysisRequest(
    queries=queries,
    organism="hsapiens",
    databases=["HALLMARK", "KEGG", "WIKIPATHWAYS"],
    tools=["local_ora", "enrichr", "gprofiler"],
    deadline_s=120,
    profile={"genes_of_interest": ["FLT3", "NPM1"], "pathways_of_interest": ["myeloid leukemia"]},
)


def progress(event):
    if event["type"] == "tool_done":
        print(f"  {event['tool']:<10} {event['status']:<6} {event['n_significant']} significant")


run = run_analysis(request, make_outputs=False, on_event=progress)
query = run.queries[0]
print(f"background: {run.universe_size} genes ({run.universe_source})")
print(query.consensus["tier_label"].value_counts().to_string())
print(query.consensus[["term_name", "database", "tier_label", "consensus_score", "best_padj"]].head(8).to_string(index=False))
print("key genes:", query.key_genes["gene"].head(10).tolist())
