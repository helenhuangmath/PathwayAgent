"""Write every output of a run (design §10.3): tables, figures, text, Excel, HTML, manifest, methods."""
from __future__ import annotations

import json
import platform
import time
from datetime import datetime
from pathlib import Path

import pandas as pd

from .. import __version__
from ..config import DATABASES, FAMILIES
from ..core.schema import note_level, safe_folder
from ..viz import static as viz
from .findings import key_findings, tool_problems
from .html import render_html

CONS_COLS = ["rank", "term_name", "database", "term_key", "tier_label", "consensus_score", "tool_support",
             "n_families_sig", "best_padj", "median_padj", "rra_q", "direction", "term_size", "n_hit_genes",
             "hit_genes", "tools_significant", "loo_rank_range", "depends_on", "theme_id", "S_sig", "S_sup",
             "S_eff", "direction_consistency", "specificity", "pathway_of_interest", "url"]


def _emit(cb, **ev):
    if cb:
        try:
            cb(ev)
        except Exception:
            pass


def _safe(name: str) -> str:
    return safe_folder(name)


def query_folder(q) -> str:
    """Output folder of a list: set by the pipeline (unique per run), else derived from its name."""
    return getattr(q, "folder", "") or safe_folder(q.name)


def write_query(qr, run, qdir: Path) -> dict:
    qdir.mkdir(parents=True, exist_ok=True)
    (qdir / "tools").mkdir(exist_ok=True)
    figs = {}
    q = qr.query
    alpha = run.request.alpha
    status = pd.DataFrame([r.summary() for r in qr.tool_results])
    status["databases"] = status["databases"].apply(lambda x: ",".join(x) if isinstance(x, list) else x)
    status.to_csv(qdir / "tool_status.tsv", sep="\t", index=False)
    if q.mapping is not None:
        q.mapping.to_csv(qdir / "id_mapping.tsv", sep="\t", index=False)
    if len(qr.records):
        qr.records.to_parquet(qdir / "all_results.parquet", index=False)
        qr.records.to_csv(qdir / "all_results.tsv.gz", sep="\t", index=False)
    cons = qr.consensus
    if len(cons):
        cols = [c for c in CONS_COLS if c in cons.columns] + [c for c in cons.columns if c.startswith("padj__")]
        cons.loc[cons["tier"] > 0, cols].to_csv(qdir / "consensus_terms.tsv", sep="\t", index=False)
        cons.to_parquet(qdir / "consensus_all.parquet", index=False)
    if len(qr.themes):
        qr.themes.to_csv(qdir / "themes.tsv", sep="\t", index=False)
    if qr.key_genes is not None and len(qr.key_genes):
        qr.key_genes.to_csv(qdir / "key_genes.tsv", sep="\t", index=False)

    # per-tool tables + figures (goal 1)
    for r in qr.tool_results:
        if r.status != "ok" or not len(r.records):
            continue
        rec = r.records.sort_values("padj")
        rec.to_csv(qdir / "tools" / f"{_safe(r.tool)}.tsv", sep="\t", index=False)
        f1 = viz.tool_dotplot(rec, f"{q.name}: {viz.tool_label(r.tool)} top terms", qdir / "figures" / "tools" /
                              f"{_safe(r.tool)}_dotplot", alpha=alpha)
        f2 = viz.tool_network(rec, f"{q.name}: {viz.tool_label(r.tool)} enrichment map", qdir / "figures" / "tools" /
                              f"{_safe(r.tool)}_network", alpha=alpha)
        figs[f"tool:{r.tool}"] = [x for x in (f1, f2) if x]

    from ..pipeline import REPLICATES
    ran = [r.tool for r in qr.tool_results if r.status in ("ok", "empty")]
    # one tool set, one order, in every figure: replicates (e.g. clusterProfiler == local ORA) left out
    tools_ran = [t for t in ran if not (t in REPLICATES and REPLICATES[t] in ran)]
    tool_dbs = {r.tool: r.databases for r in qr.tool_results if r.status in ("ok", "empty")}
    F = qdir / "figures"
    th = qr.themes
    if len(cons):
        figs["consensus_bar"] = viz.consensus_bar(cons, th, f"{q.name}: consensus pathways by theme",
                                                  F / "01_consensus_bar")
        png, cy = viz.theme_network(cons, th, f"{q.name}: enrichment map of consensus themes",
                                    F / "02_theme_network")
        figs["theme_network"] = png
        if cy:
            (qdir / "theme_network.cyjs").write_text(json.dumps({"elements": cy}), encoding="utf-8")
            figs["_cy"] = cy
        figs["evidence_bubble"] = viz.evidence_bubble(cons, th, tools_ran, tool_dbs,
                                                      f"{q.name}: evidence per tool", F / "03_evidence_bubble",
                                                      alpha=alpha)
        figs["theme_tool"] = viz.theme_tool_squares(qr.records, th, tools_ran,
                                                    f"{q.name}: theme support across tools", F / "04_theme_tool",
                                                    alpha=alpha)
        figs["key_gene_bubble"] = viz.key_gene_bubble(qr.key_genes, th, f"{q.name}: key genes",
                                                      F / "05_key_gene_bubble")
        figs["gene_theme"] = viz.gene_theme_heatmap(qr.key_genes, th, f"{q.name}: key genes × themes",
                                                    F / "06_gene_theme_heatmap")
        figs["tool_overlap"] = viz.tool_overlap(qr.records, tools_ran, f"{q.name}: agreement between tools",
                                                F / "07_tool_overlap", alpha=alpha)
        ms = next((r for r in qr.tool_results if r.tool == "metascape" and r.status == "ok"), None)
        if ms is not None:
            figs["metascape_clusters"] = viz.metascape_clusters(
                cons, th, ms.extra.get("clusters", []), f"{q.name}: Metascape clusters vs consensus themes",
                F / "09_metascape_clusters")
        from ..db.landscape import load_landscape
        sigdb = cons[cons["tier"] > 0]["database"].value_counts()
        for db in [d for d in ("GO_BP", "REACTOME", "KEGG", "WIKIPATHWAYS") if sigdb.get(d, 0) >= 3][:2]:
            L = load_landscape(run.request.organism, db)
            figs[f"landscape_{db}"] = viz.term_landscape(L, cons, db, f"{q.name}: {viz.DB_LABEL.get(db, db)} term landscape",
                                                         F / f"08_landscape_{db}")

    # Excel workbook
    with pd.ExcelWriter(qdir / "results.xlsx", engine="openpyxl") as xw:
        pd.DataFrame({"PathwayAgent": [f"query: {q.name}", f"organism: {run.request.organism}",
                                       f"universe: {run.universe_size} genes ({run.universe_source})",
                                       "sheets: consensus, themes, key_genes, tool_status, one per tool",
                                       "tiers: ROBUST > SUPPORTED > SINGLE-TOOL (see methods.txt)"]}
                     ).to_excel(xw, sheet_name="README", index=False)
        if len(cons):
            cons.loc[cons["tier"] > 0, [c for c in CONS_COLS if c in cons.columns]].to_excel(
                xw, sheet_name="consensus", index=False)
        if len(qr.themes):
            qr.themes.to_excel(xw, sheet_name="themes", index=False)
        if qr.key_genes is not None and len(qr.key_genes):
            qr.key_genes.to_excel(xw, sheet_name="key_genes", index=False)
        status.to_excel(xw, sheet_name="tool_status", index=False)
        for r in qr.tool_results:
            if r.status == "ok" and len(r.records):
                r.records.sort_values("padj").head(2000).to_excel(xw, sheet_name=_safe(r.tool)[:31], index=False)
    qr.figures = figs
    return figs


_LEVEL_WORD = {"info": "NOTE", "warning": "WARNING", "error": "ERROR"}


def text_summary(run) -> str:
    L = []
    rq = run.request
    L.append("PathwayAgent — pathway analysis report")
    L.append("=" * 78)
    L.append(f"Run: {run.run_id}   organism: {rq.organism}   universe: {run.universe_size} genes "
             f"({run.universe_source})")
    L.append(f"Databases: {', '.join(rq.databases)}")
    L.append(f"Tools requested: {', '.join(rq.tools)}")
    L.append(f"Min/max set size: {rq.min_size}/{rq.max_size}   alpha: {rq.alpha}   timings: {run.timings}")
    if getattr(run, "project_note", ""):
        L.append(f"Project note (from the profile): {run.project_note}")
    for w in run.warnings:
        L.append(f"{_LEVEL_WORD[note_level(w)]}: {w}")
    for qr in run.queries:
        q = qr.query
        m = q.mapping
        n_in = len(m) if m is not None else len(q.genes)
        L.append("")
        L.append("#" * 78)
        L.append(f"# {q.name}: {n_in} input genes, {len(q.genes)} mapped"
                 + (" (ranked list)" if q.is_ranked else ""))
        L.append("#" * 78)
        if q.is_ranked and q.score_source:
            L.append(f"Ranked by: {q.score_source}")
        L.append("Tools:")
        for r in qr.tool_results:
            s = r.summary()
            L.append(f"  {s['tool']:<20} {s['status']:<8} {s['runtime_s']:>6.1f}s  "
                     f"{s['n_significant']:>5} significant / {s['n_tested']:>6} tested  {s['message'][:90]}")
        problems = tool_problems(qr)
        if problems:
            L.append(f"  WARNING: {problems}")
        for w in qr.warnings:
            L.append(f"  {_LEVEL_WORD[note_level(w)]}: {w}")
        L.append("\nKey findings:")
        for f in key_findings(qr, rq.alpha):
            head = f"T{f['rank']} [{f['tier']}] {f['name']}: " if f["kind"] == "theme" else ""
            L.append(f"  - {head}{f['text']}")
        c = qr.consensus
        if len(c):
            counts = c["tier_label"].value_counts()
            L.append(f"\nConsensus: {counts.get('ROBUST', 0)} ROBUST, {counts.get('SUPPORTED', 0)} SUPPORTED, "
                     f"{counts.get('SINGLE-TOOL', 0)} SINGLE-TOOL terms")
            L.append("\nTop consensus terms:")
            for r in c[c["tier"] > 0].head(20).itertuples():
                genes = ",".join(r.hit_genes.split(";")[:10])
                L.append(f"  {r.rank:>3}. [{r.tier_label:<11}] {str(r.term_name)[:60]} ({r.database})  score={r.consensus_score:.1f}"
                         f"  tools={r.tool_support}  best padj={r.best_padj:.2g}  genes: {genes}")
            pats = (rq.profile or {}).get("pathways_of_interest") or []
            if pats and "pathway_of_interest" in c.columns:
                hits = c[c["pathway_of_interest"] & (c["tier"] > 0)]
                L.append(f"\nPathways of interest ({', '.join(str(p) for p in pats)}): {len(hits)} significant "
                         f"consensus term(s) match")
                for r in hits.head(15).itertuples():
                    L.append(f"  {r.rank:>3}. [{r.tier_label:<11}] {str(r.term_name)[:60]} ({r.database})  "
                             f"score={r.consensus_score:.1f}  best padj={r.best_padj:.2g}")
        if len(qr.themes):
            L.append("\nThemes (terms clustered by shared genes across databases):")
            for t in qr.themes.head(10).itertuples():
                frag = "  [fragile: best local term loses significance without any one of its hit genes]" \
                    if getattr(t, "fragile", False) else ""
                L.append(f"  T{t.theme_rank:<2} [{t.tier_label:<11}] {str(t.theme_name)[:60]}  score={t.theme_score:.1f}"
                         f"  {t.n_terms} terms from {t.databases}  core genes: {','.join(t.core_genes.split(';')[:8])}"
                         f"{frag}")
        kg = qr.key_genes
        if kg is not None and len(kg):
            L.append("\nKey genes for follow-up:")
            for g in kg.head(15).itertuples():
                L.append(f"  {g.rank:>3}. {g.gene:<12} score={g.gene_score:>7.1f}  {g.why[:140]}")
        L.append("\nTop 5 terms per tool:")
        for r in qr.tool_results:
            if r.status == "ok" and len(r.records):
                top = r.records.sort_values("padj").head(5)
                L.append(f"  {r.tool}:")
                for x in top.itertuples():
                    L.append(f"      {str(x.term_name)[:70]:<70} {x.database:<12} padj={x.padj:.2g}  k={x.overlap}")
    return "\n".join(L) + "\n"


def methods_text(run) -> str:
    rq = run.request
    ran = sorted({r.tool for qr in run.queries for r in qr.tool_results if r.status in ("ok", "empty")})
    vers = {}
    for qr in run.queries:
        for r in qr.tool_results:
            if r.version:
                vers[r.tool] = r.version
    lm = run.library_manifest
    tool_versions = ", ".join(f"{t} ({vers.get(t, 'n/a')})" for t in ran)
    ignoring = list(getattr(run, "tools_ignoring_universe", []) or [])
    bg_note = (f"The user-supplied background was not applied by {', '.join(ignoring)}, which "
               f"{'tests' if len(ignoring) == 1 else 'test'} against "
               f"{'its' if len(ignoring) == 1 else 'their'} own background. ") if ignoring else ""
    gp_note = ("g:Profiler P values are the service's own FDR-adjusted values; raw P is not returned. "
               if any(t.startswith("gprofiler") for t in ran) else "")
    if any("ordered query limited" in str((r.extra or {}).get("note", ""))
           for qr in run.queries for r in qr.tool_results if r.tool == "gprofiler_ordered"):
        gp_note += ("The g:Profiler ordered query was limited to the top 5,000 ranked genes, as the local mHG "
                    "test is. ")
    skipped_ora = any(r.status == "skipped" and r.message.startswith("genome-wide ranked table")
                      for qr in run.queries for r in qr.tool_results)
    ora_note = ("For genome-wide ranked tables the over-representation tools were not run, because the whole "
                "table is not a selected gene list; only the ranked tests were used. " if skipped_ora else "")
    return (
        f"Pathway enrichment was performed with PathwayAgent v{__version__} ({datetime.now():%Y-%m-%d}). "
        f"Gene symbols were mapped to official {rq.organism} symbols using MGI/HGNC tables (synonyms resolved "
        f"when unambiguous). Gene sets ({', '.join(rq.databases)}) were compiled locally from MSigDB "
        f"{lm.get('msigdb_release', '')} (GO, Reactome, Hallmark), the KEGG REST API, WikiPathways "
        f"({lm.get('WIKIPATHWAYS', '')}) and the Enrichr DisGeNET library. The background universe was "
        f"{run.universe_source} ({run.universe_size} genes); for each database only annotated genes were used "
        f"as background. {bg_note}Sets with {rq.min_size}-{rq.max_size} genes were tested. "
        f"The following tools were run: {tool_versions}. "
        "Local over-representation analysis used the one-sided hypergeometric test with Benjamini-Hochberg "
        "correction per database; ranked lists were additionally analysed with a minimum-hypergeometric "
        f"(ordered) test. {ora_note}External services were queried with all results requested where supported. "
        f"{gp_note}"
        "Terms were matched across tools by identifier (GO, KEGG, Reactome, WikiPathways) or normalised name. "
        "For each term a consensus score (0-100) combined family-balanced median significance (40%), "
        "fraction of eligible tools reporting padj < "
        f"{rq.alpha} (30%), effect-size percentile (15%) and direction consistency (15%), multiplied by a "
        "specificity factor penalising very large or very general terms; tools only count as evidence for "
        "terms in databases they cover. Tiers: ROBUST (significant in >=2 tools, >=60% support, "
        "family-averaged median of -log10 adjusted P (capped at 10) of at least 2, consistent direction, "
        ">=2 method families when available), SUPPORTED (>=2 tools, "
        ">=30% support), SINGLE-TOOL. Rank consistency was summarised by Robust Rank Aggregation (Kolde et "
        "al., Bioinformatics 2012). Significant terms were clustered into themes by Cohen's kappa of shared "
        "hit genes (average linkage, kappa 0.3), and key genes were ranked by their weighted membership in "
        "ROBUST/SUPPORTED themes.\n\nCite the underlying tools: Enrichr (Kuleshov et al. 2016), g:Profiler "
        "(Kolberg et al. 2023), Reactome (Milacic et al. 2024), STRING (Szklarczyk et al. 2023), "
        "clusterProfiler (Wu et al. 2021), ReactomePA (Yu & He 2016), fgsea (Korotkevich et al. 2021), "
        "blitzGSEA (Lachmann et al. 2022), Metascape (Zhou et al. 2019), MSigDB (Liberzon et al. 2015).\n")


def write_outputs(run, ctx, on_event=None, started: float | None = None, outputs_started: float | None = None):
    """Write every file of the run. With `started` (the time the run began) the timings of the run are
    completed before the summary and the report are written, so both print the true total."""
    out = run.outdir
    folders = set()
    for i, qr in enumerate(run.queries):
        folder = query_folder(qr.query)
        if folder.casefold() in folders:         # lists not named by the pipeline (direct use of the writer)
            folder = f"{folder}_{i + 1}"
        folders.add(folder.casefold())
        qr.query.folder = folder
        _emit(on_event, type="stage", stage="figures", query=qr.query.name, index=i + 1, n=len(run.queries))
        write_query(qr, run, out / folder)
    now = time.time()
    if outputs_started is not None:
        run.timings["outputs_s"] = round(now - outputs_started, 2)
    if started is not None:
        run.timings["total_s"] = round(now - started, 2)
    (out / "summary.txt").write_text(text_summary(run), encoding="utf-8")
    (out / "methods.txt").write_text(methods_text(run), encoding="utf-8")
    (out / "report.html").write_text(render_html(run), encoding="utf-8")


def write_manifest(run):
    rq = run.request
    man = {
        "pathwayagent_version": __version__, "run_id": run.run_id, "created": datetime.now().isoformat(),
        "python": platform.python_version(), "organism": rq.organism,
        "parameters": {"databases": rq.databases, "tools": rq.tools, "min_size": rq.min_size,
                       "max_size": rq.max_size, "alpha": rq.alpha, "deadline_s": rq.deadline_s,
                       "local_only": rq.local_only, "min_ranked_for_gsea": rq.min_ranked_for_gsea},
        "universe": {"size": run.universe_size, "source": run.universe_source,
                     "not_applied_by": list(getattr(run, "tools_ignoring_universe", []) or [])},
        "library": run.library_manifest, "timings": run.timings, "warnings": run.warnings,
        "notes": [{"level": note_level(w), "text": str(w)} for w in run.warnings],
        "queries": [{"name": qr.query.name, "folder": query_folder(qr.query),
                     "n_genes_mapped": len(qr.query.genes), "ranked": qr.query.is_ranked,
                     "ranked_by": qr.query.score_source,
                     "tools": [r.summary() for r in qr.tool_results]} for qr in run.queries],
        "families": FAMILIES, "database_labels": DATABASES,
    }
    (run.outdir / "manifest.json").write_text(json.dumps(man, indent=2, default=str), encoding="utf-8")
