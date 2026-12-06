"""
R-based tools through one persistent R worker (design §7.3):
clusterProfiler (shared library + native enrichGO), ReactomePA (native), fgsea (shared library).

Whether R can be used is probed once per process (r_status): Rscript must run and the packages the
worker loads must be installed. A tool whose R packages are missing is reported as
"skipped: R package X missing" without starting a worker. A worker that exits while it is being
started or used raises at once with the last lines R wrote to stderr.
"""
from __future__ import annotations

import atexit
import json
import os
import queue
import subprocess
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd

from ..config import ORGANISMS, RSCRIPT
from ..core.schema import QueryInput
from .base import Adapter, RunContext, resolve_key

WORKER_R = Path(__file__).resolve().parent.parent / "rworker" / "worker.R"
# worker.R loads these three when it starts, so every R tool needs them
R_CORE = ("jsonlite", "clusterProfiler", "fgsea")
R_OPTIONAL = ("ReactomePA", "GO.db", "AnnotationDbi") + tuple(o["orgdb"] for o in ORGANISMS.values())
PROBE_TIMEOUT = 60


class RWorker:
    """A long-lived Rscript process; requests are serialised with a lock."""

    def __init__(self, rscript: str | None = None, startup_timeout: float = 90):
        self.rscript = rscript
        self.startup_timeout = startup_timeout
        self.proc = None
        self.versions = {}
        self._lock = threading.Lock()
        self._out: queue.Queue = queue.Queue()
        self._stderr: list[str] = []
        self._readers: list[threading.Thread] = []
        self._n = 0

    def _reader(self, stream, sink):
        try:
            for line in iter(stream.readline, ""):
                sink(line)
        except ValueError:          # stream closed by stop()
            pass

    def start(self):
        if self.proc and self.proc.poll() is None:
            return
        self.stop()                 # a worker that has exited: release its pipes before starting a new one
        self._out = out = queue.Queue()
        self._stderr = err = []

        def on_stdout(line: str):
            if line.startswith("@@JSON@@"):
                out.put(json.loads(line[len("@@JSON@@"):]))

        proc = subprocess.Popen([self.rscript or RSCRIPT, "--vanilla", str(WORKER_R)], stdin=subprocess.PIPE,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1,
                                encoding="utf-8", errors="replace")
        self._readers = [threading.Thread(target=self._reader, args=(proc.stdout, on_stdout), daemon=True),
                         threading.Thread(target=self._reader, args=(proc.stderr, err.append), daemon=True)]
        for t in self._readers:
            t.start()
        self.proc = proc
        msg = self._wait(proc, out, self.startup_timeout, "start")
        self.versions = msg.get("versions", {})

    def _stderr_tail(self) -> str:
        return " ".join("".join(self._stderr[-5:])[-500:].split())

    def _wait(self, proc, out: queue.Queue, timeout: float, what: str) -> dict:
        """Next reply of the worker. Raises at once when the R process has exited, else after `timeout`."""
        deadline = time.time() + timeout
        while True:
            try:
                return out.get(timeout=0.2)
            except queue.Empty:
                pass
            code = proc.poll()
            if code is not None:
                for t in self._readers:          # let the readers collect what R wrote before it exited
                    t.join(timeout=1)
                try:
                    return out.get_nowait()
                except queue.Empty:
                    pass
                tail = self._stderr_tail()
                self.stop()
                raise RuntimeError(f"R worker exited during {what} (exit code {code}); stderr: {tail or '(empty)'}")
            if time.time() > deadline:
                tail = self._stderr_tail()
                self.stop()
                raise TimeoutError(f"R worker did not answer within {timeout:.0f}s ({what}); stderr: "
                                   f"{tail or '(empty)'}")

    def call(self, task: str, args: dict, timeout: float = 120) -> dict:
        with self._lock:
            self.start()
            proc, out = self.proc, self._out
            self._n += 1
            req = {"id": self._n, "task": task, "args": args}
            try:
                proc.stdin.write(json.dumps(req) + "\n")
                proc.stdin.flush()
            except (OSError, ValueError) as exc:
                tail = self._stderr_tail()
                self.stop()
                raise RuntimeError(f"R worker is not running ({exc}); stderr: {tail or '(empty)'}") from exc
            msg = self._wait(proc, out, timeout, f"task {task}")
        if not msg.get("ok"):
            raise RuntimeError(f"R task {task} failed: {msg.get('error')}")
        return msg["result"]

    def stop(self):
        """Kill the R process if it runs, wait for it, and close its three pipes."""
        proc, self.proc = self.proc, None
        if proc is None:
            return
        if proc.poll() is None:
            proc.kill()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            pass
        for t in self._readers:
            if t is not threading.current_thread():
                t.join(timeout=2)
        for stream in (proc.stdin, proc.stdout, proc.stderr):
            try:
                stream.close()
            except (OSError, ValueError):
                pass


def _n_workers() -> int:
    """R workers in the pool: PATHWAYAGENT_R_WORKERS, else the CPUs this process may use, from 2 to 4.

    With two workers the R tasks of a multi-list run queue behind each other: in the tutorial run (three lists,
    nine R tasks of 8-17 s) the last one passed the 60 s deadline. Each worker is one R process (about 1 GB
    with clusterProfiler loaded), so the pool stays small."""
    env = os.environ.get("PATHWAYAGENT_R_WORKERS", "").strip()
    if env.isdigit() and int(env) > 0:
        return int(env)
    try:
        cpus = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        cpus = os.cpu_count() or 2
    return max(2, min(4, cpus))


N_WORKERS = _n_workers()
_pool: queue.Queue | None = None
_all_workers: list[RWorker] = []
_wlock = threading.Lock()


class _Lease:
    """Borrow a free worker from the pool for one call (so slow tasks don't block fast ones)."""

    def __init__(self):
        global _pool
        with _wlock:
            if _pool is None:
                _pool = queue.Queue()
                for _ in range(N_WORKERS):
                    w = RWorker()
                    _all_workers.append(w)
                    _pool.put(w)

    @property
    def versions(self) -> dict:
        return next((w.versions for w in _all_workers if w.versions), {})

    def call(self, task: str, args: dict, timeout: float = 120, holder=None) -> dict:
        """Run one task. `holder` (an RAdapter) is told which worker it holds, so cancel() can stop it."""
        w = _pool.get()
        try:
            if holder is not None:
                if holder._cancelled:
                    raise RuntimeError("cancelled: the run deadline passed before an R worker was free")
                holder._active = w
            return w.call(task, args, timeout)
        finally:
            if holder is not None:
                holder._active = None
            _pool.put(w)

    def start(self):
        for w in _all_workers:
            threading.Thread(target=w.start, daemon=True).start()


def get_worker() -> _Lease:
    return _Lease()


def shutdown_workers() -> None:
    """Stop every R worker of this process (they restart on the next call)."""
    for w in list(_all_workers):
        try:
            w.stop()
        except Exception:
            pass


atexit.register(shutdown_workers)


# ── availability probe ─────────────────────────────────────────────────────

_status: dict[str, dict] = {}
_status_lock = threading.Lock()


def _probe(rscript: str) -> dict:
    if not Path(rscript).exists():
        return {"ok": False, "reason": f"Rscript not found at {rscript}", "installed": set()}
    pkgs = R_CORE + R_OPTIONAL
    code = ("for (p in c(" + ",".join(f'"{p}"' for p in pkgs) + ")) "
            'cat("@@PKG@@", p, nzchar(system.file(package = p)), "\\n")')
    try:
        p = subprocess.run([rscript, "--vanilla", "-e", code], capture_output=True, text=True, timeout=PROBE_TIMEOUT,
                           stdin=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        return {"ok": False, "reason": f"Rscript at {rscript} did not answer within {PROBE_TIMEOUT}s",
                "installed": set()}
    except OSError as exc:
        return {"ok": False, "reason": f"Rscript at {rscript} could not be started ({exc})", "installed": set()}
    found = {}
    for line in p.stdout.splitlines():
        parts = line.split()
        if len(parts) == 3 and parts[0] == "@@PKG@@":
            found[parts[1]] = parts[2] == "TRUE"
    if p.returncode != 0 or not found:
        tail = " ".join((p.stderr or p.stdout or "").split())[-300:]
        return {"ok": False, "reason": f"Rscript at {rscript} failed (exit code {p.returncode}): {tail or 'no output'}",
                "installed": set()}
    installed = {k for k, v in found.items() if v}
    missing = [k for k in R_CORE if k not in installed]
    reason = _missing_text(missing, rscript) if missing else ""
    return {"ok": not missing, "reason": reason, "installed": installed}


def _missing_text(missing: list[str], rscript: str) -> str:
    return (f"R package{'s' if len(missing) > 1 else ''} {', '.join(missing)} missing "
            f"(checked with {rscript}; install, or set PATHWAYAGENT_RSCRIPT to another R)")


def r_status(refresh: bool = False) -> dict:
    """Probe R once per process: {'ok', 'reason', 'installed'}. ok = Rscript runs and R_CORE is installed."""
    rscript = RSCRIPT
    with _status_lock:
        if refresh or rscript not in _status:
            _status[rscript] = _probe(rscript)
        return _status[rscript]


def r_available() -> bool:
    """True when Rscript runs and the packages the worker needs (jsonlite, clusterProfiler, fgsea) are installed."""
    return r_status()["ok"]


def r_unavailable_reason(extra_packages: tuple = ()) -> str | None:
    """None when R and the given extra packages are usable, else the reason to report as 'skipped'."""
    st = r_status()
    if not st["ok"]:
        return st["reason"]
    missing = [p for p in extra_packages if p not in st["installed"]]
    return _missing_text(missing, RSCRIPT) if missing else None


def _ratio(s) -> float:
    try:
        a, b = str(s).split("/")
        return int(a) / max(int(b), 1)
    except Exception:
        return np.nan


def _enrich_table_to_records(adapter: Adapter, q: QueryInput, ctx: RunContext, tables: dict,
                             ids_are_library: bool) -> pd.DataFrame:
    lib = ctx.library
    recs = []
    for db, rows in tables.items():
        if not rows:
            continue
        df = pd.DataFrame(rows).rename(columns={"p.adjust": "p_adjust"})
        for r in df.itertuples(index=False):
            if ids_are_library and r.ID in lib.set_pos:
                row = lib.set_pos[r.ID]
                key, name = lib.sets["term_key"].iat[row], lib.sets["name"].iat[row]
            else:
                key, _ = resolve_key(lib, db, r.ID, r.Description)
                name = r.Description
            gr, br = _ratio(r.GeneRatio), _ratio(r.BgRatio)
            n_q = int(str(r.GeneRatio).split("/")[1])
            n_u = int(str(r.BgRatio).split("/")[1])
            recs.append(adapter.base_record(
                q, database=db, term_id=r.ID, term_key=key, term_name=name,
                term_size=int(str(r.BgRatio).split("/")[0]), query_size=n_q, universe_size=n_u,
                overlap=int(r.Count), pval=r.pvalue, padj=r.p_adjust, effect=gr / br if br else np.nan, effect_type="fold_enrichment", direction=0,
                hit_genes=str(r.geneID).split("/") if isinstance(r.geneID, str) else []))
    return pd.DataFrame(recs)


class RAdapter(Adapter):
    r_task = ""
    timeout = 120

    _active = None                # the RWorker this adapter is waiting on, if any
    _cancelled = False

    def r_packages(self, ctx) -> tuple:
        """R packages this tool needs on top of R_CORE."""
        return ()

    def applicable(self, q, ctx):
        reason = super().applicable(q, ctx)
        if reason:
            return reason
        return r_unavailable_reason(self.r_packages(ctx))      # -> "skipped: R package X missing ..."

    def cancel(self):
        """Deadline passed: stop the R worker this task holds, so its thread ends instead of waiting."""
        self._cancelled = True
        w = self._active
        if w is not None:
            w.stop()

    def _universe(self, ctx):
        return sorted(ctx.universe_symbols) if ctx.explicit_universe else []

    @staticmethod
    def _genes_in(q: QueryInput, ctx: RunContext, always: bool = False) -> list:
        """List genes inside the background. clusterProfiler's enricher/enrichGO/enrichPathway count list genes
        outside the universe in the query size, so they must not be sent (with a 12,000-gene background
        clusterprofiler reported 0 significant terms where local_ora, the same test, reported 41)."""
        if always or ctx.explicit_universe:
            return [g for g in q.genes if g in ctx.universe_symbols]
        return list(q.genes)


class ClusterProfiler(RAdapter):
    """clusterProfiler::enricher on the SAME gene sets as the local engine (method-only comparison)."""
    name, family, method, mode = "clusterprofiler", "F1_ORA", "hypergeometric (clusterProfiler::enricher)", "shared_library"
    databases = ("GO_BP", "GO_MF", "GO_CC", "KEGG", "REACTOME", "WIKIPATHWAYS", "HALLMARK", "DISGENET")
    tests_whole_list = True

    def _run(self, q: QueryInput, ctx: RunContext):
        w = get_worker()
        # the universe is always sent (the library universe, or the user background), so the list is always
        # restricted to it, exactly as local_ora does
        args = {"genes": self._genes_in(q, ctx, always=True), "universe": sorted(ctx.universe_symbols),
                "gmts": {db: ctx.library.gmt(db) for db in self.covered(ctx)},
                "min_size": ctx.request.min_size, "max_size": ctx.request.max_size}
        res = w.call("enricher", args, self.timeout, holder=self)
        self.version = f"clusterProfiler {w.versions.get('clusterProfiler', '')}"
        return _enrich_table_to_records(self, q, ctx, res, ids_are_library=True), {}


class ClusterProfilerGO(RAdapter):
    """clusterProfiler with its own org.*.eg.db GO annotation (GOALL, as enrichGO uses; native mode).
    The propagated table is built once and cached to library/<org>/rcache (enrichGO rebuilds it per call)."""
    name, family, method, mode = "clusterprofiler_go", "F1_ORA", "hypergeometric (clusterProfiler, org.db GO)", "native"
    timeout = 300
    databases = ("GO_BP", "GO_MF", "GO_CC")
    tests_whole_list = True

    def r_packages(self, ctx):
        cache = ctx.library.path / "rcache"     # with the cached GO tables the org database is not needed
        if all((cache / f"orgdb_go_{d.split('_')[1]}.rds").exists() for d in self.covered(ctx)):
            return ()
        return (ORGANISMS[ctx.organism]["orgdb"], "GO.db", "AnnotationDbi")

    def _run(self, q: QueryInput, ctx: RunContext):
        w = get_worker()
        args = {"genes": self._genes_in(q, ctx), "universe": self._universe(ctx), "organism": ctx.organism,
                "cache_dir": str(ctx.library.path / "rcache"),
                "onts": [d.split("_")[1] for d in self.covered(ctx)],
                "min_size": ctx.request.min_size, "max_size": ctx.request.max_size}
        res = w.call("enrichgo", args, self.timeout, holder=self)
        self.version = f"clusterProfiler {w.versions.get('clusterProfiler', '')} + org db"
        return _enrich_table_to_records(self, q, ctx, res, ids_are_library=False), {}


class ReactomePA(RAdapter):
    name, family, method, mode = "reactomepa", "F1_ORA", "hypergeometric (ReactomePA::enrichPathway)", "native"
    databases = ("REACTOME",)
    tests_whole_list = True

    def r_packages(self, ctx):
        return ("ReactomePA", ORGANISMS[ctx.organism]["orgdb"])

    def _run(self, q: QueryInput, ctx: RunContext):
        w = get_worker()
        args = {"genes": self._genes_in(q, ctx), "universe": self._universe(ctx), "organism": ctx.organism,
                "min_size": ctx.request.min_size, "max_size": ctx.request.max_size}
        res = w.call("reactomepa", args, self.timeout, holder=self)
        self.version = "ReactomePA + reactome.db"
        return _enrich_table_to_records(self, q, ctx, res, ids_are_library=False), {}


class FGSEA(RAdapter):
    name, family, method, mode = "fgsea", "F2_GSEA", "fgseaMultilevel", "shared_library"
    databases = ("KEGG", "REACTOME", "WIKIPATHWAYS", "HALLMARK", "GO_BP", "GO_MF", "GO_CC")
    needs_ranked = True

    def _run(self, q: QueryInput, ctx: RunContext):
        w = get_worker()
        genes = [g for g in q.genes if g in ctx.universe_symbols]
        args = {"genes": genes, "scores": [q.scores[g] for g in genes],
                "gmts": {db: ctx.library.gmt(db) for db in self.covered(ctx)},
                "min_size": ctx.request.min_size, "max_size": ctx.request.max_size}
        res = w.call("fgsea", args, self.timeout, holder=self)
        self.version = f"fgsea {w.versions.get('fgsea', '')}"
        lib = ctx.library
        recs = []
        for db, rows in res.items():
            for r in rows:
                row = lib.set_pos.get(r["pathway"])
                recs.append(self.base_record(
                    q, database=db, term_id=r["pathway"],
                    term_key=lib.sets["term_key"].iat[row] if row is not None else r["pathway"],
                    term_name=lib.sets["name"].iat[row] if row is not None else r["pathway"],
                    term_size=r["size"], overlap=r["size"], query_size=len(genes),
                    pval=r["pval"], padj=r["padj"], effect=r["NES"], effect_type="NES",
                    direction=int(np.sign(r["NES"] or 0)), hit_genes=str(r["leadingEdge"]).split(";")))
        return pd.DataFrame(recs), {}
