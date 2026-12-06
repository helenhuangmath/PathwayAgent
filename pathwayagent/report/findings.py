"""Key findings of one gene list: the few statements a reader needs before the tables.

Used at the top of each list's tab in the HTML report, in summary.txt and in the web app.
"""
from __future__ import annotations

import pandas as pd

# statuses that mean "the tool was asked and did not answer" (not: skipped because it does not apply)
FAILED = ("error", "timeout")


def tool_problems(qr) -> str:
    """One sentence naming the tools that failed or timed out; empty when every tool answered."""
    bad = [f"{r.tool} ({r.status})" for r in qr.tool_results if r.status in FAILED]
    if not bad:
        return ""
    return (f"{len(bad)} tool(s) did not return a result: {', '.join(bad)}. The consensus uses the remaining "
            f"tools; the tool table gives the reason.")


def key_findings(qr, alpha: float = 0.05, n_themes: int = 4, n_genes: int = 8) -> list[dict]:
    """
    Findings as dicts with 'kind' and 'text':
      summary  counts of consensus terms and of tools that answered
      theme    one per top theme (also 'rank', 'tier', 'name')
      genes    the top key genes
      caution  what limits the interpretation
      none     nothing significant
    """
    from ..viz.static import DB_LABEL, disp

    ok = [r for r in qr.tool_results if r.status == "ok"]
    asked = [r for r in qr.tool_results if r.status != "skipped"]
    c, th, kg = qr.consensus, qr.themes, qr.key_genes
    if c is None or not len(c) or not (c["tier"] > 0).any():
        if not asked:
            return [{"kind": "none", "text": "No tool could be run on this list: see the tool table."}]
        if not ok and all(r.status in FAILED for r in asked):
            return [{"kind": "none", "text": "No tool returned a result: see the tool table for the errors."}]
        return [{"kind": "none", "text": f"No pathway reaches adjusted P < {alpha:g} in any of the "
                                         f"{len(asked)} tool(s) that were run."}]
    cnt = c["tier_label"].value_counts()
    n_r, n_s, n_1 = (int(cnt.get(k, 0)) for k in ("ROBUST", "SUPPORTED", "SINGLE-TOOL"))
    out = [{"kind": "summary",
            "text": f"{n_r} ROBUST and {n_s} SUPPORTED pathways (plus {n_1} found by a single tool), grouped "
                    f"into {len(th)} theme(s). {len(ok)} of {len(asked)} tools returned results."}]
    if th is not None and len(th):
        strong = th[th["best_tier"] <= 2]
        lead = c.drop_duplicates("term_key").set_index("term_key")
        for t in (strong if len(strong) else th).head(n_themes if len(strong) else 3).itertuples():
            dbs = ", ".join(DB_LABEL.get(d, d) for d in str(t.databases).split("|") if d)
            support = lead["tool_support"].get(t.lead_term, "") if "tool_support" in lead else ""
            genes = ", ".join(str(t.core_genes).split(";")[:6])
            parts = [f"{t.n_terms} term(s) from {dbs}" if dbs else f"{t.n_terms} term(s)"]
            if support:
                parts.append(f"top term significant in {support} tools")
            parts.append(f"best adjusted P {t.best_padj:.1g}")
            if genes:
                parts.append(f"core genes {genes}")
            if bool(getattr(t, "fragile", False)):
                parts.append("fragile: its best term loses significance without any one of its hit genes")
            out.append({"kind": "theme", "rank": int(t.theme_rank), "tier": str(t.tier_label),
                        "name": disp(t.theme_name), "text": "; ".join(parts) + "."})
        if not len(strong):
            out.append({"kind": "caution", "text": "No theme is supported by two tools: the themes above come "
                                                    "from single tools and are exploratory."})
    if kg is not None and len(kg):
        genes = kg["gene"].head(n_genes).tolist()
        why = "genes that recur across the top themes and tools"
        if "input_score" in kg and pd.notna(kg["input_score"]).any():
            why += ", weighted by their input score"
        out.append({"kind": "genes", "text": f"Key genes for follow-up ({why}): {', '.join(genes)}."})
    return out
