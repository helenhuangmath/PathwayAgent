"""
Project profile (design §11): a free-text note about the experiment, genes and pathways of interest.
Used for highlighting only, never to change statistics (design §1.6):

  genes_of_interest     marked in key_genes.tsv (column gene_of_interest) and in figure 05
  pathways_of_interest  case-insensitive substrings; matching consensus terms get
                        pathway_of_interest = True in consensus_terms.tsv and are listed in summary.txt
                        and the HTML report
  background            free text about the experiment, printed in summary.txt and the report header.
                        It is NOT a gene universe; the background gene list is given with --universe.

Example profile.yaml:
    project: Tex_vs_Tmem
    organism: mmusculus
    background: >
      CD8 T cells from chronic vs acute infection ...
    genes_of_interest: [Tox, Tcf7, Pdcd1]
    pathways_of_interest: ["type I interferon", "TCR signaling"]
"""
from __future__ import annotations

from pathlib import Path

import yaml


def load_profile(path: str | Path | None) -> dict:
    if not path:
        return {}
    d = yaml.safe_load(Path(path).read_text(encoding="utf-8-sig")) or {}
    d.setdefault("genes_of_interest", [])
    d.setdefault("pathways_of_interest", [])
    d.setdefault("background", "")
    return d


def interest_hits(profile: dict | None, consensus) -> list[str]:
    """Consensus terms matching the profile's pathways of interest (case-insensitive substring)."""
    pats = [str(p).lower().strip() for p in ((profile or {}).get("pathways_of_interest") or []) if str(p).strip()]
    if not pats or consensus is None or consensus.empty:
        return []
    names = consensus["term_name"].astype(str).str.lower()
    return consensus.loc[names.apply(lambda n: any(p in n for p in pats)), "term_key"].tolist()
