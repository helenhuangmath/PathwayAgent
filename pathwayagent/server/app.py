"""
Local web app + REST API (design §13.1-13.2).

  pathwayagent serve            -> http://127.0.0.1:8765
  POST /api/v1/jobs             JSON AnalysisRequest-like body -> {job_id}
  POST /api/v1/jobs/upload      multipart: file + params (JSON string)
  GET  /api/v1/jobs/{id}        status, per-tool progress, results summary when done
  GET  /api/v1/jobs/{id}/events Server-Sent Events stream of progress
  GET  /api/v1/options          organisms, databases, tools, presets
  GET  /api/v1/health           also readable cross-origin (used by the docs site's launch page)
  GET  /results/<run>/...       every output file (report.html, TSV, figures)
"""
from __future__ import annotations

import asyncio
import json
import os
import threading
import time
import uuid
import webbrowser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Optional

import pandas as pd
from fastapi import FastAPI, File, Form, Header, HTTPException, UploadFile
from fastapi.responses import FileResponse, JSONResponse, Response, StreamingResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from .. import __version__
from ..adapters import PLANNED, REGISTRY
from ..config import DATABASES, DEFAULT_DATABASES, DEFAULTS, FAMILIES, ORGANISMS, PRESETS, RESULTS_DIR
from ..core.inputs import InputError, parse_bytes, parse_text
from ..core.schema import AnalysisRequest, QueryInput, note_level, split_notes
from ..pipeline import run_analysis

STATIC = Path(__file__).resolve().parent / "static"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

app = FastAPI(title="PathwayAgent", version=__version__)
app.mount("/results", StaticFiles(directory=str(RESULTS_DIR)), name="results")
app.mount("/examples", StaticFiles(directory=str(STATIC / "examples")), name="examples")
EXEC = ThreadPoolExecutor(max_workers=2)
JOBS: dict[str, dict] = {}
MAX_FINISHED_JOBS = 50      # finished jobs kept in memory; their result files stay on disk


class ListIn(BaseModel):
    name: str
    genes: list[str]
    scores: Optional[list[float]] = None


class JobIn(BaseModel):
    text: Optional[str] = None            # pasted genes / table (auto-detected)
    lists: Optional[list[ListIn]] = None  # or explicit lists
    name: str = "query"
    organism: str = "auto"
    preset: Optional[str] = "standard"
    tools: Optional[list[str]] = None
    databases: list[str] = list(DEFAULT_DATABASES)
    universe: Optional[str] = None
    min_size: int = DEFAULTS["min_size"]
    max_size: int = DEFAULTS["max_size"]
    alpha: float = DEFAULTS["alpha"]
    deadline_s: float = DEFAULTS["deadline_s"]
    local_only: bool = False
    genes_of_interest: Optional[list[str]] = None
    pathways_of_interest: Optional[list[str]] = None   # substrings; matching consensus terms are flagged
    background_note: Optional[str] = None              # free text about the experiment, shown in the report


def _build_request(job: JobIn, parsed: Optional[list[QueryInput]] = None) -> AnalysisRequest:
    """`parsed`: lists already read from an uploaded file (added to those given in the body)."""
    queries: list[QueryInput] = list(parsed or [])
    if job.lists:
        for l in job.lists:
            sc = dict(zip(l.genes, l.scores)) if l.scores else None
            if l.genes:
                queries.append(QueryInput(name=l.name, genes=list(l.genes), scores=sc, raw_genes=list(l.genes)))
    if job.text and job.text.strip():
        try:
            queries.extend(parse_text(job.text, name=job.name or "query"))
        except InputError as exc:
            raise HTTPException(400, str(exc)) from exc
    if not queries:
        raise HTTPException(400, "No genes supplied.")
    # tools omitted -> the preset; an empty selection is a mistake, not a request for the preset
    if job.tools is not None and not job.tools:
        raise HTTPException(400, "No tool selected: choose at least one tool, or a preset.")
    if not job.databases:
        raise HTTPException(400, "No database selected: choose at least one database.")
    if not 0 < job.alpha < 1:
        raise HTTPException(400, "The FDR threshold (alpha) must be between 0 and 1.")
    tools = job.tools or PRESETS.get(job.preset or "standard", PRESETS["standard"])
    universe = None
    if job.universe and job.universe.strip():
        universe = [x for x in job.universe.replace(",", "\n").split() if x.strip()]
    return AnalysisRequest(queries=queries, organism=job.organism, universe=universe,
                           databases=job.databases, tools=tools, min_size=job.min_size, max_size=job.max_size,
                           alpha=job.alpha, deadline_s=job.deadline_s, local_only=job.local_only,
                           profile={"genes_of_interest": job.genes_of_interest or [],
                                    "pathways_of_interest": job.pathways_of_interest or [],
                                    "background": job.background_note or ""})


def _records(df: pd.DataFrame, cols: list[str], n: int) -> list[dict]:
    if df is None or df.empty:
        return []
    cols = [c for c in cols if c in df.columns]
    return json.loads(df[cols].head(n).to_json(orient="records"))


def _notes(messages) -> list[dict]:
    return [{"level": note_level(m), "text": str(m)} for m in messages]


def _summarise(run) -> dict:
    from ..report.findings import key_findings, tool_problems
    from ..report.writer import query_folder

    # messages about one list go with that list ("notes" of the query); "warnings" keeps every message
    run_notes, list_notes = split_notes(run.warnings, [qr.query.name for qr in run.queries])
    out = {"run_id": run.run_id, "report": f"/results/{run.outdir.name}/report.html",
           "summary_txt": f"/results/{run.outdir.name}/summary.txt", "timings": run.timings,
           "warnings": run.warnings, "notes": _notes(run_notes), "alpha": run.request.alpha,
           "organism": run.request.organism, "universe_size": run.universe_size,
           "queries": []}
    root = RESULTS_DIR.resolve()
    for qr in run.queries:
        folder = query_folder(qr.query)
        base = f"/results/{run.outdir.name}/{folder}"
        problems = tool_problems(qr)
        figs = {k: "/results/" + Path(v).resolve().relative_to(root).as_posix()
                for k, v in qr.figures.items() if isinstance(v, str)}
        out["queries"].append({
            "name": qr.query.name, "n_genes": len(qr.query.genes), "warnings": qr.warnings,
            "n_input": len(qr.query.mapping) if qr.query.mapping is not None else len(qr.query.genes),
            "ranked": qr.query.is_ranked,
            "notes": ([{"level": "warning", "text": problems}] if problems else [])
                     + _notes(list_notes[qr.query.name]) + _notes(qr.warnings),
            "findings": key_findings(qr, run.request.alpha),
            "downloads": {name: f"{base}/{name}" for name in ("results.xlsx", "consensus_terms.tsv", "themes.tsv",
                                                               "key_genes.tsv")
                          if (run.outdir / folder / name).exists()},
            "tools": [r.summary() for r in qr.tool_results],
            "consensus": _records(qr.consensus[qr.consensus["tier"] > 0] if len(qr.consensus) else qr.consensus,
                                  ["rank", "tier_label", "term_name", "database", "consensus_score", "tool_support",
                                   "best_padj", "hit_genes", "url"], 60),
            "themes": _records(qr.themes, ["theme_rank", "tier_label", "theme_name", "theme_score", "n_terms",
                                           "databases", "core_genes", "fragile"], 20),
            "key_genes": _records(qr.key_genes, ["rank", "gene", "gene_score", "n_themes", "n_tools", "why"], 30),
            "figures": figs, "network": qr.figures.get("_cy"),
            "folder": base,
        })
    return out


def _run_job(job_id: str, req: AnalysisRequest):
    job = JOBS[job_id]

    def on_event(ev):
        ev["t"] = round(time.time() - job["started"], 2)
        job["events"].append(ev)

    try:
        job["status"] = "running"
        run = run_analysis(req, outdir=RESULTS_DIR / f"web_{job_id}", on_event=on_event)
        job["result"] = _summarise(run)
        job["status"] = "done"
    except Exception as exc:
        job["status"] = "error"
        job["error"] = f"{type(exc).__name__}: {exc}"
        job["events"].append({"type": "error", "message": job["error"]})


def _prune_jobs() -> None:
    """Forget the oldest finished jobs beyond MAX_FINISHED_JOBS (a long-running server would keep them all)."""
    finished = [j for j in JOBS.values() if j["status"] in ("done", "error")]
    for j in sorted(finished, key=lambda j: j["started"])[:max(0, len(finished) - MAX_FINISHED_JOBS)]:
        JOBS.pop(j["id"], None)


def _submit(req: AnalysisRequest) -> str:
    _prune_jobs()
    job_id = uuid.uuid4().hex[:10]
    JOBS[job_id] = {"id": job_id, "status": "queued", "events": [], "started": time.time(), "result": None,
                    "queries": [q.name for q in req.queries], "tools": req.tools}
    EXEC.submit(_run_job, job_id, req)
    return job_id


@app.get("/")
def index():
    return FileResponse(STATIC / "index.html")


# The documentation site's "Launch web app" page asks this endpoint whether PathwayAgent is running
# on the visitor's machine. Only the health check is readable from other origins; it reveals the
# version and nothing else. The private-network header answers the browser's preflight for a public
# page contacting localhost.
_HEALTH_CORS = {"Access-Control-Allow-Origin": "*", "Access-Control-Allow-Methods": "GET, OPTIONS",
                "Access-Control-Allow-Headers": "*", "Access-Control-Allow-Private-Network": "true"}


@app.get("/api/v1/health")
def health():
    return JSONResponse({"ok": True, "version": __version__}, headers=_HEALTH_CORS)


@app.options("/api/v1/health")
def health_preflight():
    return Response(status_code=204, headers=_HEALTH_CORS)


def _tool_label(name: str) -> str:
    from ..viz.static import tool_label
    return tool_label(name)


class PreviewIn(BaseModel):
    text: str = ""
    name: str = "query"


def _preview(queries: list[QueryInput]) -> dict:
    return {"lists": [{"name": q.name, "n_genes": len(q.genes), "ranked": q.is_ranked,
                       "ranked_by": q.score_source, "notes": list(q.notes), "first_genes": q.genes[:5]}
                      for q in queries]}


@app.post("/api/v1/preview")
def preview(body: PreviewIn):
    """How the pasted text will be read (lists, sizes, ranking column); nothing is run."""
    try:
        return _preview(parse_text(body.text, name=body.name or "query"))
    except InputError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.post("/api/v1/preview/upload")
async def preview_upload(file: UploadFile = File(...)):
    try:
        return _preview(parse_bytes(await file.read(), file.filename or "upload"))
    except InputError as exc:
        raise HTTPException(400, str(exc)) from exc


@app.get("/api/v1/options")
def options():
    return {"organisms": {k: v["label"] for k, v in ORGANISMS.items()}, "databases": DATABASES,
            "default_databases": DEFAULT_DATABASES, "families": FAMILIES, "presets": PRESETS,
            "tools": {n: {"label": _tool_label(n), "family": c.family, "method": c.method, "web": c.web,
                          "databases": list(c.databases),
                          "needs_ranked": c.needs_ranked or c.needs_scores} for n, c in REGISTRY.items()},
            "planned": PLANNED, "defaults": DEFAULTS}


@app.post("/api/v1/jobs")
def create_job(job: JobIn):
    return {"job_id": _submit(_build_request(job))}


@app.post("/api/v1/jobs/upload")
async def create_job_upload(file: UploadFile = File(...), params: str = Form("{}")):
    try:
        p = JobIn(**json.loads(params or "{}"))
    except ValueError as exc:                  # not JSON, or a field of the wrong type
        raise HTTPException(400, f"params is not a valid job description: {exc}") from exc
    # the file decides the format: an Excel workbook is read as a workbook, anything else as text
    try:
        parsed = parse_bytes(await file.read(), file.filename or "upload")
    except InputError as exc:
        raise HTTPException(400, str(exc)) from exc
    if not parsed and not p.lists:
        raise HTTPException(400, f"No genes found in {file.filename or 'the uploaded file'}.")
    p.text = None
    return {"job_id": _submit(_build_request(p, parsed))}


@app.get("/api/v1/jobs/{job_id}")
def get_job(job_id: str):
    job = JOBS.get(job_id)
    if not job:
        raise HTTPException(404, "unknown job")
    return JSONResponse({k: v for k, v in job.items() if k != "started"} |
                        {"elapsed_s": round(time.time() - job["started"], 1)})


@app.get("/api/v1/jobs/{job_id}/events")
async def job_events(job_id: str, last_event_id: Optional[str] = Header(None)):
    if job_id not in JOBS:
        raise HTTPException(404, "unknown job")
    # every event carries its index as id: a browser that reconnects sends Last-Event-ID and the stream
    # continues after it instead of replaying the run
    start = int(last_event_id) + 1 if last_event_id and last_event_id.isdigit() else 0

    async def stream():
        i = start
        while True:
            job = JOBS.get(job_id)
            if job is None:
                return
            evs = job["events"]
            while i < len(evs):
                yield f"id: {i}\ndata: {json.dumps(evs[i], default=str)}\n\n"
                i += 1
            if job["status"] in ("done", "error") and i >= len(job["events"]):
                yield f"data: {json.dumps({'type': 'finished', 'status': job['status']})}\n\n"
                return
            await asyncio.sleep(0.25)

    return StreamingResponse(stream(), media_type="text/event-stream")


def warm_up():
    """Load libraries and start the R worker in the background so the first job is fast."""
    def _w():
        try:
            from ..core.idmap import get_mapper
            from ..core.library import get_library
            for org in ORGANISMS:
                try:
                    get_library(org)
                    get_mapper(org)
                except FileNotFoundError:
                    pass
            from ..adapters.rtools import get_worker, r_available
            if r_available():
                get_worker().start()
        except Exception as exc:
            print(f"[PathwayAgent] warm-up warning: {exc}")
    threading.Thread(target=_w, daemon=True).start()


def _port_free(host: str, port: int) -> bool:
    import socket

    with socket.socket(socket.AF_INET6 if ":" in host else socket.AF_INET, socket.SOCK_STREAM) as s:
        # As the server does on POSIX: a port just released by a stopped PathwayAgent counts as free.
        # Not on Windows, where this option would let the bind succeed on a port that is in use.
        if os.name != "nt":
            s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        try:
            s.bind((host, port))
        except OSError:
            return False
    return True


def _running_version(url: str) -> Optional[str]:
    """Version of a PathwayAgent already answering at url, else None."""
    import requests

    try:
        with requests.Session() as s:
            s.trust_env = False          # never ask a configured proxy for this computer's own address
            j = s.get(f"{url}/api/v1/health", timeout=2).json()
    except (requests.RequestException, ValueError):
        return None
    return str(j.get("version", "?")) if isinstance(j, dict) and j.get("ok") else None


def serve(port: int = 8765, open_browser: bool = True, host: str = "127.0.0.1"):
    import uvicorn

    # A browser cannot open the wildcard address; the app itself is always reachable on loopback.
    browse_host = {"0.0.0.0": "127.0.0.1", "::": "[::1]"}.get(host, f"[{host}]" if ":" in host else host)
    if not _port_free(host, port):
        url = f"http://{browse_host}:{port}"
        version = _running_version(url)
        if version:                      # a second start (a second double-click): reuse the running app
            print(f"[PathwayAgent] version {version} is already running on {url}")
            if open_browser:
                webbrowser.open(url)
            return
        taken = port
        port = next((p for p in range(taken + 1, taken + 51) if _port_free(host, p)), None)
        if port is None:
            raise SystemExit(f"[PathwayAgent] ports {taken}-{taken + 50} are in use; choose one with --port")
        print(f"[PathwayAgent] port {taken} is used by another program; using {port} instead")
    warm_up()
    url = f"http://{browse_host}:{port}"
    print(f"[PathwayAgent] serving on {url}  (Ctrl+C to stop)")
    if open_browser:
        threading.Timer(1.5, lambda: webbrowser.open(url)).start()
    uvicorn.run(app, host=host, port=port, log_level="warning")
