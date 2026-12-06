"""
External web-service adapters (design §6): Enrichr, g:Profiler, Reactome, STRING.

Each adapter:
  * requests ALL tested terms where the service allows it (bug B8), so that
    "tested but not significant" is distinguishable from "not tested";
  * maps hit genes back to the user's symbols;
  * tags every row with a canonical term_key (bug B9) and a database type.
"""
from __future__ import annotations

import random
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from .. import __version__
from ..core import cache
from ..core.schema import QueryInput
from .base import Adapter, RunContext, resolve_key

UA = {"User-Agent": f"PathwayAgent/{__version__}"}
TIMEOUT = 45
# polite per-service concurrency limits (avoid HTTP 429 when many lists run at once)
_SEM = {"enrichr": threading.Semaphore(2), "gprofiler": threading.Semaphore(3),
        "reactome": threading.Semaphore(3), "string": threading.Semaphore(2)}
# minimum time between two requests to the same service (Enrichr rate-limits bursts of uploads)
_MIN_INTERVAL = {"enrichr": 0.5, "string": 0.2}
_LAST = {s: 0.0 for s in _SEM}
_PACE = threading.Lock()
RETRIES_429 = 7          # HTTP 429: waits of about 1, 2, 4, 8, 15, 15, 15 s (about 1 min in all)


def _pace(service: str) -> None:
    gap = _MIN_INTERVAL.get(service, 0.0)
    if not gap:
        return
    with _PACE:
        wait = _LAST[service] + gap - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _LAST[service] = time.monotonic()


def _retry_wait(r: requests.Response, delay: float) -> float:
    """Wait before the next attempt: the exponential backoff, or Retry-After when the server asks for longer.

    Enrichr answers 429 with "Retry-After: 1" while the limit is still in force; honouring only that
    value used up every retry within a few seconds (smoke run L, 2026-12-02).
    """
    ra = r.headers.get("Retry-After", "")
    asked = float(ra) if ra.isdigit() else 0.0
    return min(max(asked, delay) * random.uniform(1.0, 1.25), 15.0)


def http(service: str, method: str, url: str, retries: int = 4, **kw) -> requests.Response:
    """HTTP call with a per-service semaphore, pacing, and retry/backoff on 429, 5xx and connection errors."""
    kw.setdefault("timeout", TIMEOUT)
    kw.setdefault("headers", UA)
    delay = 1.0
    attempt = 0
    while True:
        try:
            with _SEM[service]:
                _pace(service)
                r = requests.request(method, url, **kw)
            limit = max(retries, RETRIES_429) if r.status_code == 429 else retries
            if r.status_code == 429 or r.status_code >= 500:
                if attempt >= limit:
                    r.raise_for_status()
                time.sleep(_retry_wait(r, delay))
                delay *= 2
                attempt += 1
                continue
            r.raise_for_status()
            return r
        except (requests.ConnectionError, requests.Timeout):
            if attempt >= retries:
                raise
            time.sleep(delay)
            delay *= 2
            attempt += 1


# ─────────────────────────────── Enrichr ─────────────────────────────────────

ENRICHR = "https://maayanlab.cloud/Enrichr/"
SPEEDRICHR = "https://maayanlab.cloud/speedrichr/api/"    # Enrichr with a user background
_ENRICHR_PATTERNS = {
    # database: (regex for library name, species of library symbols)
    "GO_BP": (r"^GO_Biological_Process_(\d{4})$", "human"),
    "GO_MF": (r"^GO_Molecular_Function_(\d{4})$", "human"),
    "GO_CC": (r"^GO_Cellular_Component_(\d{4})$", "human"),
    "KEGG": (r"^KEGG_(\d{4})(?:_Human)?$", "human"),
    "REACTOME": (r"^Reactome_(?:Pathways_)?(\d{4})$", "human"),
    "WIKIPATHWAYS": (r"^WikiPathways?_(\d{4})_{species}$", "native"),
    "HALLMARK": (r"^MSigDB_Hallmark_(\d{4})$", "human"),
    "DISGENET": (r"^DisGeNET$", "human"),
}


def _enrichr_libraries() -> list[str]:
    def fetch():
        d = http("enrichr", "GET", ENRICHR + "datasetStatistics").json()
        return [x["libraryName"] for x in d["statistics"]]
    libs, _ = cache.cached("enrichr_libs", 1, fetch)
    return libs


def pick_enrichr_library(db: str, organism: str, libs: list[str]) -> tuple[str | None, str]:
    pat, sp = _ENRICHR_PATTERNS[db]
    species = "Mouse" if organism == "mmusculus" else "Human"
    pat = pat.replace("{species}", species)
    best, best_year = None, -1
    for name in libs:
        m = re.match(pat, name)
        if m:
            year = int(m.group(1)) if m.groups() else 0
            if year > best_year:
                best, best_year = name, year
    return best, ("native" if sp == "native" else "human")


class Enrichr(Adapter):
    """Enrichr Fisher test. Without a user background it tests against the genes of the chosen library;
    with one, the list and the background go to Enrichr's background endpoint (speedrichr)."""
    name, family, method = "enrichr", "F1_ORA", "Fisher exact (Enrichr)"
    web = True
    databases = tuple(_ENRICHR_PATTERNS)
    version = "Enrichr API"
    tests_whole_list = True
    uses_user_universe = True         # via speedrichr when the user supplies a background

    def _run(self, q: QueryInput, ctx: RunContext):
        libs = _enrichr_libraries()
        human_mode = ctx.organism != "hsapiens"
        # with a user background only list genes inside it are tested, as in the local tools
        genes = [g for g in q.genes if g in ctx.universe_symbols] if ctx.user_universe else list(q.genes)
        uni = sorted(ctx.universe_symbols) if ctx.user_universe else []
        # symbol lists: human libraries get orthologs, species libraries get upper-cased symbols
        back: dict[str, dict[str, str]] = {"human": {}, "native": {}}
        lists, bgs = {}, {}
        if human_mode:
            orth = []
            for g in genes:
                for o in ctx.mapper.ortholog.get(g, []):
                    back["human"].setdefault(o.upper(), g)
                    orth.append(o)
            lists["human"] = sorted(set(orth))
            lists["native"] = sorted({g.upper() for g in genes})
            back["native"] = {g.upper(): g for g in genes}
            bgs["human"] = sorted({o for g in uni for o in ctx.mapper.ortholog.get(g, []) if o})
            bgs["native"] = sorted({g.upper() for g in uni})
        else:
            lists["human"] = lists["native"] = list(genes)
            back["human"] = back["native"] = {g.upper(): g for g in genes}
            bgs["human"] = bgs["native"] = list(uni)

        chosen = {}
        for db in self.covered(ctx):
            lib, sp = pick_enrichr_library(db, ctx.organism, libs)
            if lib and lists[sp]:
                chosen[db] = (lib, sp)
        list_ids: dict[str, int] = {}
        bg_ids: dict[str, str] = {}
        id_lock = threading.Lock()

        def list_id(sp: str) -> int:
            """Upload each list once (bug B14), lazily — skipped entirely on a full cache hit."""
            with id_lock:
                if sp not in list_ids:
                    base = SPEEDRICHR if uni else ENRICHR
                    r = http("enrichr", "POST", base + "addList",
                             files={"list": (None, "\n".join(lists[sp])), "description": (None, "PathwayAgent")})
                    list_ids[sp] = r.json()["userListId"]
                return list_ids[sp]

        def background_id(sp: str) -> str:
            with id_lock:
                if sp not in bg_ids:
                    r = http("enrichr", "POST", SPEEDRICHR + "addbackground",
                             data={"background": "\n".join(bgs[sp])}, timeout=TIMEOUT * 2)
                    bg_ids[sp] = r.json()["backgroundid"]
                return bg_ids[sp]

        def enrich(db):
            lib, sp = chosen[db]
            payload = {"lib": lib, "genes": lists[sp]}
            if uni:
                payload["background"] = bgs[sp]

            def fetch():
                if uni:
                    lid, bid = list_id(sp), background_id(sp)
                    r = http("enrichr", "POST", SPEEDRICHR + "backgroundenrich",
                             data={"userListId": lid, "backgroundid": bid, "backgroundType": lib},
                             timeout=TIMEOUT * 2)
                else:
                    r = http("enrichr", "GET", ENRICHR + "enrich",
                             params={"userListId": list_id(sp), "backgroundType": lib})
                return r.json().get(lib, [])
            rows, _ = cache.cached("enrichr_bg" if uni else "enrichr", payload, fetch)
            return db, lib, sp, rows

        recs = []
        used = {}
        with ThreadPoolExecutor(max_workers=8) as pool:
            for db, lib, sp, rows in pool.map(enrich, list(chosen)):
                used[db] = lib
                n_list = len(lists[sp])
                for row in rows:
                    _, term, p, odds, comb, genes, padj = row[:7]
                    key, lrow = resolve_key(ctx.library, db, "", term)
                    hits = sorted({back[sp].get(g.upper(), g) for g in genes})
                    recs.append(self.base_record(
                        q, database=db, term_id=term, term_key=key, term_name=re.sub(
                            r"\s*\(GO:\d+\)$|\s+R-HSA-\d+$|\s+WP\d+$", "", term),
                        term_size=ctx.library.sets["size"].iat[lrow] if lrow is not None else None,
                        query_size=n_list, overlap=len(genes), pval=p, padj=padj,
                        effect=odds, effect_type="odds_ratio", direction=0, hit_genes=hits))
        extra = {"libraries": used,
                 "note": "mouse genes mapped to human orthologs for human-symbol libraries" if human_mode else ""}
        return pd.DataFrame(recs), extra


# ─────────────────────────────── g:Profiler ──────────────────────────────────

GPROFILER = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
_GP_SOURCES = {"GO_BP": "GO:BP", "GO_MF": "GO:MF", "GO_CC": "GO:CC", "KEGG": "KEGG",
               "REACTOME": "REAC", "WIKIPATHWAYS": "WP"}
_GP_BACK = {v: k for k, v in _GP_SOURCES.items()}
MAX_ORDERED = 5000        # genes sent in an ordered query (local_mhg also stops at rank 5,000)
EVIDENCE_LIMIT = 1000     # above this query size, per-gene evidence is fetched for significant terms only


class GProfiler(Adapter):
    name, family, method = "gprofiler", "F1_ORA", "hypergeometric (g:Profiler g:GOSt)"
    web = True
    databases = tuple(_GP_SOURCES)
    version = "g:Profiler API"
    tests_whole_list = True
    ordered = False

    def _run(self, q: QueryInput, ctx: RunContext):
        genes = q.ranked_genes() if self.ordered else list(q.genes)
        notes = []
        if self.ordered and len(genes) > MAX_ORDERED:
            # an ordered query tests every prefix of the ranking; beyond the top few thousand genes the
            # answer grows past 1 GB and 90 s (finding c) while adding nothing local_mhg would not cut too
            notes.append(f"ordered query limited to the top {MAX_ORDERED} of {len(genes)} ranked genes")
            genes = genes[:MAX_ORDERED]
        payload = {"organism": ctx.organism, "query": genes,
                   "sources": [_GP_SOURCES[d] for d in self.covered(ctx)],
                   "user_threshold": 1.0, "all_results": True, "no_evidences": False,
                   "significance_threshold_method": "fdr", "ordered": self.ordered,
                   "domain_scope": "annotated"}
        if ctx.user_universe:
            payload["domain_scope"] = "custom"
            payload["background"] = sorted(ctx.universe_symbols)
        split = len(genes) > EVIDENCE_LIMIT
        sig_alpha = float(ctx.request.alpha)

        def post(p):
            return http("gprofiler", "POST", GPROFILER, json=p, timeout=TIMEOUT * 2).json()

        def fetch():
            if not split:
                return post(payload)
            # Large query: every tested term without the per-gene evidence (small answer), then the
            # evidence for the significant terms only, which is all that hit genes are needed for.
            data = post({**payload, "no_evidences": True})
            sig = post({**payload, "all_results": False, "user_threshold": sig_alpha})
            ev = {(r["source"], r["native"]): r.get("intersections", []) for r in sig.get("result", [])}
            for r in data.get("result", []):
                r["intersections"] = ev.get((r["source"], r["native"]), [])
            data["meta"]["genes_metadata"] = sig.get("meta", {}).get("genes_metadata") or \
                data["meta"].get("genes_metadata", {})
            return data
        # the evidence threshold follows the run's alpha; it is part of the cache key only when it is not
        # the default, so answers cached by earlier versions stay valid
        cache_key = payload if not split or sig_alpha == 0.05 else {**payload, "_evidence_alpha": sig_alpha}
        data, _ = cache.cached("gprofiler_split" if split else "gprofiler", cache_key, fetch)
        md = data["meta"]["genes_metadata"]["query"]["query_1"]
        ensgs = md.get("ensgs", [])
        ensg2in = {}
        for inp, ids in md.get("mapping", {}).items():
            for e in ids:
                ensg2in.setdefault(e, inp)
        recs = []
        for r in data.get("result", []):
            db = _GP_BACK.get(r["source"])
            if db is None:
                continue
            # intersections: one entry per query ENSG (evidence codes), NOT gene names (bug B2)
            hits = sorted({ensg2in.get(ensgs[i], ensgs[i]) for i, ev in enumerate(r.get("intersections", []))
                           if ev and i < len(ensgs)})
            key, _ = resolve_key(ctx.library, db, r["native"], r["name"])
            recs.append(self.base_record(
                q, database=db, term_id=r["native"], term_key=key, term_name=r["name"],
                term_size=r["term_size"], query_size=r["query_size"],
                universe_size=r.get("effective_domain_size"), overlap=r["intersection_size"],
                pval=None, padj=r["p_value"],   # g:Profiler reports ADJUSTED p only (bug B3)
                padj_method="g:Profiler FDR", effect=(r["intersection_size"] / max(r["query_size"], 1)) /
                (r["term_size"] / max(r.get("effective_domain_size", 1), 1)),
                effect_type="fold_enrichment", direction=0, hit_genes=hits))
        # raw P is not returned: pval stays empty and finalize_records ranks these rows on padj
        if split:
            notes.append(f"hit genes listed for terms with adjusted P < {sig_alpha:g} only (large query)")
        return pd.DataFrame(recs), {"version": data["meta"].get("version", ""), "note": "; ".join(notes)}


class GProfilerOrdered(GProfiler):
    """g:Profiler ordered query = minimum-hypergeometric family (bug B4)."""
    name, family, method = "gprofiler_ordered", "F3_RANK", "ordered query / mHG (g:Profiler)"
    needs_scores = True
    ordered = True
    tests_whole_list = False          # tests prefixes of the ranking, so a genome-wide table is valid input


# ─────────────────────────────── Reactome ────────────────────────────────────

REACTOME = "https://reactome.org/AnalysisService/"


class Reactome(Adapter):
    name, family, method = "reactome", "F1_ORA", "hypergeometric (Reactome AnalysisService)"
    web = True
    databases = ("REACTOME",)
    version = "Reactome AnalysisService"
    tests_whole_list = True
    uses_user_universe = False        # tests against all of Reactome

    def _run(self, q: QueryInput, ctx: RunContext):
        genes = list(q.genes)
        payload = {"genes": genes, "organism": ctx.organism}

        def fetch():
            url = (REACTOME + "identifiers/projection?interactors=false&pageSize=5000&page=1"
                   "&sortBy=ENTITIES_PVALUE&order=ASC&resource=TOTAL&includeDisease=true")
            r = http("reactome", "POST", url, data="\n".join(genes), headers={"Content-Type": "text/plain", **UA})
            res = r.json()
            token = res["summary"]["token"]
            ids = [p["stId"] for p in res.get("pathways", [])]
            found = {}
            for i in range(0, len(ids), 200):  # found genes per pathway (bug B5)
                f = http("reactome", "POST", f"{REACTOME}token/{token}/found/all?resource=TOTAL",
                         data=",".join(ids[i:i + 200]), headers={"Content-Type": "text/plain", **UA})
                if f.ok:
                    for p in f.json():
                        found[p["pathway"]] = sorted({e["id"] for e in p.get("entities", [])})
            return {"pathways": res.get("pathways", []), "found": found,
                    "not_found": res.get("identifiersNotFound", 0), "token": token}
        data, _ = cache.cached("reactome", payload, fetch, store_if=lambda d: bool(d.get("pathways")))
        n_q = len(genes) - int(data.get("not_found", 0))
        recs = []
        for p in data["pathways"]:
            e = p["entities"]
            key, lrow = resolve_key(ctx.library, "REACTOME", p["stId"], p["name"])
            hits = data["found"].get(p["stId"], [])
            recs.append(self.base_record(
                q, database="REACTOME", term_id=p["stId"], term_key=key, term_name=p["name"],
                term_size=e.get("total"), query_size=n_q, overlap=e.get("found"),
                pval=e.get("pValue"), padj=e.get("fdr"), padj_method="Reactome FDR (BH)",
                effect=(e.get("found", 0) / max(n_q, 1)) / max(e.get("ratio", 1e-9), 1e-9),
                effect_type="fold_enrichment", direction=0, hit_genes=hits))
        return pd.DataFrame(recs), {"token": data.get("token"),
                                    "note": "projected to human pathways (Reactome projection)"}


# ─────────────────────────────── STRING ──────────────────────────────────────

STRING = "https://string-db.org/api/json/"
_STRING_CAT = {"Process": "GO_BP", "Function": "GO_MF", "Component": "GO_CC", "KEGG": "KEGG",
               "RCTM": "REACTOME", "WikiPathways": "WIKIPATHWAYS"}


STRING_ID_BATCH = 1000


def string_ids(symbols: list[str], taxon: int) -> list[str]:
    """STRING protein ids of the given symbols (best match each; unknown symbols are dropped). Cached."""
    def fetch():
        ids = set()
        for i in range(0, len(symbols), STRING_ID_BATCH):
            r = http("string", "POST", STRING + "get_string_ids", timeout=TIMEOUT * 2,
                     data={"identifiers": "\r".join(symbols[i:i + STRING_ID_BATCH]), "species": taxon,
                           "limit": 1, "echo_query": 1, "caller_identity": "pathwayagent"})
            ids.update(x["stringId"] for x in r.json() if x.get("stringId"))
        return sorted(ids)
    ids, _ = cache.cached("string_ids", {"symbols": symbols, "species": taxon}, fetch)
    return ids


class StringDB(Adapter):
    """STRING functional enrichment (hypergeometric). Returns significant terms only.

    Without a user background STRING tests against its whole proteome; with one, the background is
    mapped to STRING ids and sent as background_string_identifiers.
    """
    name, family, method = "string", "F1_ORA", "hypergeometric (STRING)"
    web = True
    databases = tuple(_STRING_CAT.values())
    version = "STRING API"
    tests_whole_list = True
    uses_user_universe = True         # background_string_identifiers when the user supplies a background

    def _run(self, q: QueryInput, ctx: RunContext):
        taxon = 10090 if ctx.organism == "mmusculus" else 9606
        genes = [g for g in q.genes if g in ctx.universe_symbols] if ctx.user_universe else list(q.genes)
        if not genes:
            return pd.DataFrame(), {"note": "no list gene is in the background"}
        payload = {"identifiers": "\r".join(genes), "species": taxon, "caller_identity": "pathwayagent"}
        n_bg = None
        if ctx.user_universe:
            bg = string_ids(sorted(ctx.universe_symbols), taxon)
            n_bg = len(bg)
            payload["background_string_identifiers"] = "\r".join(bg)

        def fetch():
            enr = http("string", "POST", STRING + "enrichment", data=payload).json()
            try:
                ppi = http("string", "POST", STRING + "ppi_enrichment", data=payload, retries=1).json()
            except requests.RequestException:
                ppi = []
            return {"enrichment": enr, "ppi": ppi}
        data, _ = cache.cached("string", payload, fetch)
        recs = []
        for r in data["enrichment"]:
            db = _STRING_CAT.get(r["category"])
            if db not in self.covered(ctx):
                continue
            key, lrow = resolve_key(ctx.library, db, r["term"], r["description"])
            recs.append(self.base_record(
                q, database=db, term_id=r["term"], term_key=key, term_name=r["description"],
                term_size=r["number_of_genes_in_background"], overlap=r["number_of_genes"],
                query_size=len(genes), universe_size=n_bg, pval=r["p_value"], padj=r["fdr"],
                padj_method="STRING FDR", effect=None, effect_type="", direction=0,
                hit_genes=sorted(r.get("inputGenes", []))))
        ppi = data.get("ppi") or [{}]
        note = "STRING returns significant terms only"
        if n_bg is not None:
            note += f"; background: {n_bg} STRING proteins mapped from the user background"
        return pd.DataFrame(recs), {"ppi_enrichment": ppi[0] if ppi else {}, "note": note}
