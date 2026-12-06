"""
Orchestrator (design §13): parse -> map IDs -> run tools in parallel under a deadline
-> harmonise -> consensus -> themes -> key genes -> figures & reports.
"""
from __future__ import annotations

import queue
import threading
import time
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Callable, Optional

import numpy as np
import pandas as pd

from .adapters import PLANNED, REGISTRY
from .adapters.base import RunContext
from .config import ORGANISMS, RESULTS_DIR
from .consensus.keygenes import key_genes, theme_fragility
from .consensus.score import consensus, stability
from .consensus.themes import build_themes
from .core.idmap import get_mapper, guess_organism
from .core.library import get_library
from .core.schema import AdapterResult, AnalysisRequest, Note, QueryInput, assign_names, empty_records
from .knowledge.profile import interest_hits


# tool -> tool it exactly reproduces (shared-library mode); reported per tool, counted once in consensus
REPLICATES = {"clusterprofiler": "local_ora"}
MAX_PARALLEL = 12          # tool tasks running at the same time
MIN_UNIVERSE = 100         # a user background with fewer library genes than this gets a warning
MINOR_FRACTION = 0.10      # fewer genes than this lost (unmapped, outside the default background): a note


def _replicate_note(records: pd.DataFrame, rep: str, ref: str) -> str:
    def by_term(tool):
        # one P value per (database, term): a term can occur twice in a tool's table (two gene sets that
        # resolve to the same term_key); the smallest P is compared, as the consensus keeps the best row
        p = records.loc[records["tool"] == tool, ["database", "term_key", "pval"]].dropna(subset=["pval"])
        return p.groupby(["database", "term_key"])["pval"].min()

    a, b = by_term(ref), by_term(rep)
    common = a.index.intersection(b.index)
    if len(common):
        diff = float(np.max(np.abs(np.log10(a.loc[common].to_numpy(dtype=float)) -
                                   np.log10(b.loc[common].to_numpy(dtype=float)))))
        agree = (f"p-values agree on {len(common)} shared terms (max |Δlog10 p| = {diff:.1e})" if diff < 1e-6 else
                 f"p-values DIFFER on {len(common)} shared terms (max |Δlog10 p| = {diff:.1e}); check the inputs")
    else:
        diff = 0.0
        agree = "no shared terms to compare"
    return Note(f"{rep} runs the same hypergeometric test on the same gene sets as {ref}: {agree}. "
                f"It is reported per tool as a cross-check but counted once in the consensus.",
                "info" if diff < 1e-6 else "warning")


@dataclass
class QueryResult:
    query: QueryInput
    tool_results: list[AdapterResult] = field(default_factory=list)
    records: pd.DataFrame = field(default_factory=empty_records)
    consensus: pd.DataFrame = field(default_factory=pd.DataFrame)
    themes: pd.DataFrame = field(default_factory=pd.DataFrame)
    key_genes: pd.DataFrame = field(default_factory=pd.DataFrame)
    figures: dict = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


@dataclass
class RunResult:
    request: AnalysisRequest
    run_id: str
    outdir: Path
    queries: list[QueryResult]
    timings: dict
    universe_size: int
    universe_source: str
    library_manifest: dict
    warnings: list[str] = field(default_factory=list)
    tools_ignoring_universe: list[str] = field(default_factory=list)   # ran, but not with the user background
    project_note: str = ""                                              # free-text "background" of the profile


def _emit(cb, **ev):
    if cb:
        try:
            cb(ev)
        except Exception:
            pass


def background_warning(ran_tools) -> str | None:
    """Sentence naming the tools that ran without the user's background (None when every tool used it)."""
    ignored = sorted(t for t in set(ran_tools) if t in REGISTRY and not REGISTRY[t].uses_user_universe)
    if not ignored:
        return None
    return ("The user-supplied background was NOT applied by: " + ", ".join(ignored) + ". These tools test "
            "against their own background (Reactome: its whole database; Metascape: as run on its site), so "
            "their P values do not reflect the background.")


def prepare(request: AnalysisRequest) -> tuple[RunContext, list[str]]:
    warnings = list(assign_names(request.queries))
    if request.organism in (None, "", "auto"):
        request.organism = guess_organism([g for q in request.queries for g in q.genes])
    lib = get_library(request.organism)
    mapper = get_mapper(request.organism)
    for q in request.queries:
        raw = q.raw_genes or q.genes
        mapped, report = mapper.map(raw)
        q.mapping = report
        if q.scores:
            # input -> symbol, mapped genes only. The report column is not used for this: with pandas 3 it
            # has dtype str and an unmapped gene is NaN there, which is truthy.
            sym = {g: s for g, s in zip(report["input"], report["symbol"]) if isinstance(s, str) and s}
            sc, n_dup = {}, 0
            for g, s in q.scores.items():
                m = sym.get(g)
                if not m:
                    continue
                if m in sc:
                    n_dup += 1
                    if abs(s) <= abs(sc[m]):       # one symbol, several input rows: the most extreme score
                        continue
                sc[m] = s
            q.scores = sc
            if n_dup:
                q.notes.append(f"{n_dup} input row(s) map to a gene symbol that is already in the list: each "
                               f"such gene keeps its most extreme score")
            mapped = [g for g, _ in sorted(sc.items(), key=lambda kv: -kv[1])]
        q.genes = mapped
        for note in q.notes:
            warnings.append(f"[{q.name}] {note}")
        n_un = int((report["symbol"].isna()).sum())
        if n_un and not mapped:
            warnings.append(Note(f"[{q.name}] none of the {len(report)} input genes could be mapped to "
                                 f"{request.organism} symbols: nothing can be tested for this list (see "
                                 f"id_mapping.tsv)", "error"))
        elif n_un:
            warnings.append(Note(f"[{q.name}] {n_un}/{len(report)} input genes could not be mapped "
                                 f"(see id_mapping.tsv)",
                                 "info" if n_un < MINOR_FRACTION * len(report) else "warning"))
    if request.universe:
        u_sym, _ = mapper.map(request.universe)
        uni = lib.gene_indices(u_sym)
        user_uni = True
        if len(uni) < MIN_UNIVERSE:
            warnings.append(f"The background has only {len(uni)} genes that are in the gene-set library "
                            f"({len(request.universe)} supplied, {len(u_sym)} mapped): too few for an enrichment "
                            f"test (at least {MIN_UNIVERSE} expected). Check the background file and the organism.")
        u_set = set(u_sym)
        for q in request.queries:
            n_out = sum(g not in u_set for g in q.genes)
            if n_out:
                warnings.append(f"[{q.name}] {n_out} of {len(q.genes)} mapped genes are not in the background "
                                f"and are not tested by the tools that use it")
        kind = "user"
    else:
        user_uni = False
        uni = lib.protein_coding_genes()
        if len(uni) >= MIN_UNIVERSE:
            kind = "protein_coding"
            warnings.append(Note(f"No background universe supplied: using the {len(uni):,} protein-coding genes "
                                 f"of the {_genome(request.organism)}. Supplying the detected/expressed genes is "
                                 f"recommended.", "info"))
            u_set = set(lib.genes[uni].tolist())
            for q in request.queries:
                n_out = sum(g not in u_set for g in q.genes)
                if n_out:
                    warnings.append(Note(f"[{q.name}] {n_out} of {len(q.genes)} mapped genes are not "
                                         f"protein-coding: they are outside the default background and are not "
                                         f"tested by the tools that use it",
                                         "info" if n_out < MINOR_FRACTION * len(q.genes) else "warning"))
        else:
            # gene table without feature types (a library not built by `pathwayagent db build`)
            kind = "annotated"
            uni = lib.annotated_genes(request.databases)
            warnings.append(Note("No background universe supplied and the gene table of this library has no "
                                 "feature types: using all genes annotated in the selected databases "
                                 "(Enrichr-style). Supplying the detected/expressed genes is recommended.", "info"))
    ctx = RunContext(request, lib, mapper, uni, set(lib.genes[uni].tolist()), user_uni, kind)
    return ctx, warnings


def _genome(organism: str) -> str:
    spec = ORGANISMS.get(organism, {})
    return f"{spec.get('label', organism).lower()} genome annotation ({spec.get('gene_source', 'gene table')})"


def universe_source(ctx: RunContext) -> str:
    if ctx.universe_kind == "user":
        return "user-supplied"
    if ctx.universe_kind == "protein_coding":
        return f"protein-coding genes of the {_genome(ctx.organism)}"
    return "annotated genes of selected databases"


def run_tools(tasks: list[tuple[QueryInput, str]], ctx: RunContext, deadline_s: float,
              on_event: Optional[Callable[[dict], None]] = None) -> dict[tuple, AdapterResult]:
    """
    Run every (query, tool) task in its own daemon thread and collect results until the deadline.
    A task still running at the deadline is reported as 'timeout' and its adapter is told to cancel
    (the R adapters stop their R worker). Daemon threads do not keep the interpreter alive, so a
    command-line run ends when its report is written even if a tool never returns.
    """
    done: queue.Queue = queue.Queue()
    gate = threading.Semaphore(MAX_PARALLEL)
    stop = threading.Event()
    adapters = {}
    alpha = ctx.request.alpha

    def work(key, adapter, q):
        with gate:
            if stop.is_set():
                return
            try:
                res = adapter.run(q, ctx)
            except Exception as exc:       # Adapter.run reports its own failures; this is the last resort
                res = AdapterResult(adapter.name, q.name, "error", f"{type(exc).__name__}: {exc}",
                                    family=adapter.family)
        done.put((key, res))

    for q, t in tasks:
        key = (q.name, t)          # list names are unique: prepare() renames duplicates (assign_names)
        if key in adapters:
            raise ValueError(f"two lists are named '{q.name}': list names must be unique")
        adapters[key] = REGISTRY[t]()
        threading.Thread(target=work, args=(key, adapters[key], q), daemon=True, name=f"pathwayagent-{t}").start()
    _emit(on_event, type="stage", stage="tools_started", n_tasks=len(adapters))
    results: dict[tuple, AdapterResult] = {}
    deadline = time.time() + deadline_s
    while len(results) < len(adapters):
        remaining = deadline - time.time()
        if remaining <= 0:
            break
        try:
            key, res = done.get(timeout=remaining)
        except queue.Empty:
            break
        res.alpha = alpha
        results[key] = res
        _emit(on_event, type="tool_done", **res.summary())
    stop.set()
    for key, adapter in adapters.items():
        if key in results:
            continue
        try:
            adapter.cancel()
        except Exception:
            pass
        res = AdapterResult(key[1], key[0], "timeout", f"no answer within the {deadline_s:.0f}s deadline",
                            deadline_s, family=adapter.family, alpha=alpha)
        results[key] = res
        _emit(on_event, type="tool_done", **res.summary())
    return results


def run_analysis(request: AnalysisRequest, outdir: str | Path | None = None,
                 on_event: Optional[Callable[[dict], None]] = None, make_outputs: bool = True) -> RunResult:
    t0 = time.time()
    timings = {}
    run_id = datetime.now().strftime("%Y%m%d_%H%M%S")
    if outdir:
        outdir = Path(outdir)
    else:
        outdir, k = RESULTS_DIR / run_id, 1
        while outdir.exists():             # a second run started within the same second
            k += 1
            outdir = RESULTS_DIR / f"{run_id}_{k}"
        run_id = outdir.name

    ctx, warnings = prepare(request)
    if make_outputs:
        outdir.mkdir(parents=True, exist_ok=True)
    timings["prepare_s"] = round(time.time() - t0, 2)
    _emit(on_event, type="stage", stage="prepared", organism=request.organism,
          universe=len(ctx.universe_idx), queries=[q.name for q in request.queries], warnings=list(warnings))

    unknown = [t for t in request.tools if t not in REGISTRY]
    for t in unknown:
        warnings.append(f"Tool '{t}' not available: {PLANNED.get(t, 'unknown tool')}")
    tools = [t for t in request.tools if t in REGISTRY]

    t_tools = time.time()
    results = run_tools([(q, t) for q in request.queries for t in tools], ctx, request.deadline_s, on_event)
    timings["tools_s"] = round(time.time() - t_tools, 2)

    late = []
    ignoring = []
    if ctx.user_universe:
        ignoring = sorted({t for (_, t), r in results.items()
                           if r.status in ("ok", "empty") and not REGISTRY[t].uses_user_universe})
        note = background_warning(ignoring)
        if note:
            late.append(note)
    if make_outputs:
        from .db.landscape import LANDSCAPE_DBS
        if not any((ctx.library.path / f"landscape_{db}.parquet").exists() for db in LANDSCAPE_DBS):
            late.append(Note("Term-landscape figures (08_landscape_*) are not drawn: this library has no "
                             "landscape tables. Install scikit-learn (pip install 'pathwayagent[landscape]') "
                             "and run `pathwayagent db build` again to add them.", "info"))
    warnings.extend(late)
    if late:
        _emit(on_event, type="stage", stage="warnings", warnings=late)

    t_cons = time.time()
    qresults = []
    profile = request.profile or {}
    interest = set(profile.get("genes_of_interest", []) or [])
    for q in request.queries:
        qr = QueryResult(q, [results[(q.name, t)] for t in tools])
        frames = [r.records for r in qr.tool_results if r.status == "ok" and len(r.records)]
        qr.records = pd.concat(frames, ignore_index=True) if frames else empty_records()
        tool_info = {r.tool: {"family": r.family, "databases": r.databases}
                     for r in qr.tool_results if r.status in ("ok", "empty")}
        # Replicates: same test on the same gene sets must not be counted twice (design §1.2).
        for rep, ref in REPLICATES.items():
            if rep in tool_info and ref in tool_info:
                tool_info.pop(rep)
                qr.warnings.append(_replicate_note(qr.records, rep, ref))
        if len(qr.records):
            c = consensus(qr.records, tool_info, ctx.library, request.alpha)
            c = stability(qr.records, tool_info, ctx.library, c, request.alpha)
            c, th = build_themes(c)
            c["pathway_of_interest"] = c["term_key"].isin(set(interest_hits(profile, c)))
            qr.consensus, qr.themes = c, theme_fragility(qr.records, th, request.alpha)
            qr.key_genes = key_genes(qr.records, c, th, q, request.alpha, interest)
            if qr.key_genes is not None and len(qr.key_genes) and qr.key_genes.attrs.get("fallback"):
                qr.warnings.append("No ROBUST/SUPPORTED themes: key genes are drawn from single-tool themes "
                                   "and should be treated as exploratory.")
        n_ran = len(tool_info)
        if n_ran < 2:
            qr.warnings.append("Fewer than two tools returned results: no cross-tool consensus possible.")
        qresults.append(qr)
        _emit(on_event, type="query_done", query=q.name,
              n_robust=int((qr.consensus.get("tier", pd.Series(dtype=int)) == 1).sum()) if len(qr.consensus) else 0)
    timings["consensus_s"] = round(time.time() - t_cons, 2)

    run = RunResult(request, run_id, outdir, qresults, timings, len(ctx.universe_idx),
                    universe_source(ctx),
                    ctx.library.manifest, warnings, tools_ignoring_universe=ignoring,
                    project_note=" ".join(str(profile.get("background") or "").split()))
    if make_outputs:
        t_out = time.time()
        from .report.writer import write_outputs
        # write_outputs sets outputs_s and total_s itself, just before the report that prints them
        write_outputs(run, ctx, on_event, started=t0, outputs_started=t_out)
    timings.setdefault("total_s", round(time.time() - t0, 2))
    if make_outputs:
        from .report.writer import write_manifest
        write_manifest(run)
    _emit(on_event, type="done", run_id=run_id, outdir=str(outdir), timings=timings)
    return run
