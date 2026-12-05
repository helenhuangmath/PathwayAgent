"""
Regression tests for the items left open after the 2026-12-02 fixes and fixed in 1.1.0
(OPEN ITEMS in debug_120126.txt). All offline: web services are replaced by stand-ins.
"""
import os
import re

import numpy as np
import pandas as pd
import pytest

from pathwayagent.core.schema import QueryInput

from conftest import ROOT, make_ctx

IFN_GENES = ["Stat1", "Irf7", "Isg15", "Mx1", "Oas1a", "Ifit1", "Ifit3", "Usp18", "Rsad2", "Bst2", "Irf9",
             "Stat2", "Ifit2", "Oasl1", "Cxcl10"]


class FakeResponse:
    def __init__(self, status=200, payload=None, headers=None):
        self.status_code, self._payload, self.headers = status, payload, headers or {}

    def json(self):
        return self._payload

    def raise_for_status(self):
        if self.status_code >= 400:
            import requests
            raise requests.HTTPError(f"{self.status_code} Client Error")


@pytest.fixture
def no_cache(monkeypatch):
    from pathwayagent.core import cache
    monkeypatch.setattr(cache, "get", lambda key: None)
    monkeypatch.setattr(cache, "put", lambda key, value: None)


@pytest.fixture
def calls(monkeypatch, no_cache):
    """Replace web.http by a recorder; `calls.answer(url) -> payload` decides each answer."""
    from pathwayagent.adapters import web

    class Recorder(list):
        answer = staticmethod(lambda url, kw: {})

    rec = Recorder()

    def fake_http(service, method, url, retries=4, **kw):
        rec.append((service, method, url, kw))
        return FakeResponse(200, rec.answer(url, kw))
    monkeypatch.setattr(web, "http", fake_http)
    return rec


# ───────────────────── finding e: Enrichr 429 with a short Retry-After ─────────────────────

def test_429_with_short_retry_after_backs_off_and_succeeds(monkeypatch):
    from pathwayagent.adapters import web
    answers = [FakeResponse(429, headers={"Retry-After": "1"})] * 6 + [FakeResponse(200, {"ok": 1})]
    seen, waits = [], []
    monkeypatch.setattr(web, "_MIN_INTERVAL", {})          # pacing waits are not part of this test
    monkeypatch.setattr(web.requests, "request", lambda *a, **k: seen.append(1) or answers[len(seen) - 1])
    monkeypatch.setattr(web.time, "sleep", waits.append)
    r = web.http("enrichr", "POST", web.ENRICHR + "addList")
    assert r.json() == {"ok": 1} and len(seen) == 7
    # backoff grows past the server's Retry-After of 1 s (old code: 1 s each, 4 retries, then failure)
    assert waits[-1] >= 8 and sum(waits) >= 30


def test_429_still_fails_after_the_retry_budget(monkeypatch):
    import requests
    from pathwayagent.adapters import web
    monkeypatch.setattr(web.requests, "request", lambda *a, **k: FakeResponse(429, headers={"Retry-After": "1"}))
    monkeypatch.setattr(web.time, "sleep", lambda s: None)
    with pytest.raises(requests.HTTPError):
        web.http("enrichr", "GET", web.ENRICHR + "enrich")


# ───────────────────── open item 6: Enrichr and STRING apply the user background ─────────────────────

def _ctx_with_background(lib, mapper, genes):
    """A list of `genes` plus one gene that is outside the background (it has a human ortholog)."""
    first = [g for g in lib.genes[lib.default_universe(["HALLMARK"])]][:3000]
    outside = next(g for g in lib.genes if g not in first and g not in genes and mapper.ortholog.get(g)
                   and mapper.map_one(g)[0] == g)
    uni = sorted(set(first) | set(genes))
    q = QueryInput("m", list(genes) + [outside], raw_genes=list(genes) + [outside])
    req, ctx = make_ctx([q], tools=["enrichr"], databases=["HALLMARK"], universe=uni)
    assert outside in q.genes and outside not in ctx.universe_symbols
    return q, ctx, outside


def test_enrichr_with_background_uses_speedrichr_and_only_genes_in_the_background(lib, mapper, calls,
                                                                                  monkeypatch):
    from pathwayagent.adapters import web
    q, ctx, outside = _ctx_with_background(lib, mapper, IFN_GENES)
    monkeypatch.setattr(web, "_enrichr_libraries", lambda: ["MSigDB_Hallmark_2020"])

    def answer(url, kw):
        if url.endswith("addList"):
            return {"userListId": 7}
        if url.endswith("addbackground"):
            return {"backgroundid": "bg1"}
        return {"MSigDB_Hallmark_2020": [[1, "Interferon Alpha Response", 1e-9, 20.0, 300.0, ["STAT1", "IRF7"],
                                          1e-7]]}
    calls.answer = answer
    df, extra = web.Enrichr()._run(q, ctx)
    urls = [c[2] for c in calls]
    assert any(u.endswith("speedrichr/api/addbackground") for u in urls)
    assert any(u.endswith("speedrichr/api/backgroundenrich") for u in urls)
    assert not any(u.startswith(web.ENRICHR) for u in urls)
    sent = next(c[3]["files"]["list"][1] for c in calls if c[2].endswith("addList")).split("\n")
    orth_outside = set(ctx.mapper.ortholog.get(outside, []))
    assert sent and not (set(sent) & orth_outside)        # the list gene outside the background is not sent
    bg = next(c[3]["data"]["background"] for c in calls if c[2].endswith("addbackground")).split("\n")
    assert "STAT1" in bg and len(bg) > 1000
    assert set(df["hit_genes"].iloc[0]) == {"Stat1", "Irf7"}
    assert web.Enrichr.uses_user_universe


def test_enrichr_without_background_uses_the_classic_endpoint(lib, calls, monkeypatch):
    from pathwayagent.adapters import web
    q = QueryInput("m", IFN_GENES, raw_genes=IFN_GENES)
    _, ctx = make_ctx([q], tools=["enrichr"], databases=["HALLMARK"])
    monkeypatch.setattr(web, "_enrichr_libraries", lambda: ["MSigDB_Hallmark_2020"])
    calls.answer = lambda url, kw: {"userListId": 7} if url.endswith("addList") else {"MSigDB_Hallmark_2020": []}
    web.Enrichr()._run(q, ctx)
    assert all(c[2].startswith(web.ENRICHR) for c in calls)


def test_string_with_background_sends_background_string_identifiers(lib, mapper, calls):
    from pathwayagent.adapters import web
    q, ctx, outside = _ctx_with_background(lib, mapper, IFN_GENES)

    def answer(url, kw):
        if url.endswith("get_string_ids"):
            ids = kw["data"]["identifiers"].split("\r")
            return [{"queryItem": s, "stringId": f"10090.{s}"} for s in ids]
        if url.endswith("ppi_enrichment"):
            return [{"p_value": 0.01}]
        return [{"category": "Process", "term": "GO:0051607", "description": "defense response to virus",
                 "number_of_genes_in_background": 120, "number_of_genes": 9, "p_value": 1e-10, "fdr": 1e-8,
                 "inputGenes": ["Stat1", "Irf7"]}]
    calls.answer = answer
    ctx.request.databases = ["GO_BP"]
    df, extra = web.StringDB()._run(q, ctx)
    enr = [c for c in calls if c[2].endswith("/enrichment")]
    assert enr and "background_string_identifiers" in enr[0][3]["data"]
    assert outside not in enr[0][3]["data"]["identifiers"].split("\r")   # outside the background: not tested
    n_bg = len(enr[0][3]["data"]["background_string_identifiers"].split("\r"))
    assert n_bg == len(ctx.universe_symbols) and df["universe_size"].iloc[0] == n_bg
    assert "background" in extra["note"] and web.StringDB.uses_user_universe


# ───────────────────── finding c: g:Profiler ordered query on a genome-wide table ─────────────────────

def test_gprofiler_ordered_caps_the_ranking_and_splits_the_evidence(lib, calls):
    from pathwayagent.adapters import web
    genes = list(lib.genes[lib.default_universe(["GO_BP"])][:12000])
    scores = {g: float(len(genes) - i) for i, g in enumerate(genes)}
    q = QueryInput("de", genes, raw_genes=genes, scores=scores)
    _, ctx = make_ctx([q], tools=["gprofiler_ordered"], databases=["GO_BP"])
    bodies = []

    def answer(url, kw):
        p = kw["json"]
        bodies.append(p)
        meta = {"genes_metadata": {"query": {"query_1": {"ensgs": ["E1", "E2"],
                                                         "mapping": {genes[0]: ["E1"], genes[1]: ["E2"]}}}},
                "version": "test"}
        row = {"source": "GO:BP", "native": "GO:0006955", "name": "immune response", "term_size": 100,
               "query_size": 5000, "effective_domain_size": 20000, "intersection_size": 2, "p_value": 1e-6}
        if not p["no_evidences"]:
            row["intersections"] = [["IEA"], ["IDA"]]
        return {"meta": meta, "result": [row]}
    calls.answer = answer
    df, extra = web.GProfilerOrdered()._run(q, ctx)
    assert len(bodies) == 2
    assert all(len(b["query"]) == web.MAX_ORDERED for b in bodies)
    assert {b["no_evidences"] for b in bodies} == {True, False}
    assert sorted(df["hit_genes"].iloc[0]) == sorted([genes[0], genes[1]])
    assert "top 5000" in extra["note"]


# ───────────────────── finding d: Mx1 and other polymorphic pseudogenes ─────────────────────

def test_mx1_maps_to_itself(mapper):
    for g in ("Mx1", "Mx2", "Oas1b"):
        sym, how = mapper.map_one(g)
        assert sym == g, (g, how)


def test_gene_table_keeps_polymorphic_pseudogenes(monkeypatch, tmp_path):
    from pathwayagent.db import build_library as b
    rpt = tmp_path / "MRK_List2.rpt"
    cols = ["MGI Accession ID", "Chr", "cM Position", "genome coordinate start", "genome coordinate end", "strand",
            "Marker Symbol", "Status", "Marker Name", "Marker Type", "Feature Type",
            "Marker Synonyms (pipe-separated)"]
    rows = [["MGI:1", "1", "", "", "", "+", "Stat1", "O", "", "Gene", "protein coding gene", ""],
            ["MGI:2", "16", "", "", "", "-", "Mx1", "O", "", "Pseudogene", "polymorphic pseudogene", "Mx"],
            ["MGI:3", "2", "", "", "", "+", "Gm999", "O", "", "Pseudogene", "pseudogene", ""]]
    rpt.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(r) for r in rows) + "\n")
    empty9 = tmp_path / "e9.rpt"
    empty9.write_text("MGI:0\t\tO\t\t\t\t\t\t0\n")
    hom = tmp_path / "hom.rpt"
    hom.write_text("DB Class Key\tNCBI Taxon ID\tSymbol\n1\t10090\tStat1\n1\t9606\tSTAT1\n")
    files = {"MRK_List2.rpt": rpt, "MGI_EntrezGene.rpt": empty9, "MRK_ENSEMBL.rpt": empty9,
             "HOM_MouseHumanSequence.rpt": hom}
    monkeypatch.setattr(b, "fetch", lambda url, name, force: files[name])
    genes, _ = b.mouse_gene_table(False)
    assert set(genes["symbol"]) == {"Stat1", "Mx1"}


# ───────────────────── open item 10: one GSEA null model for all databases ─────────────────────

def test_local_gsea_scores_all_databases_in_one_call_with_fdr_per_database(lib, monkeypatch):
    from pathwayagent.adapters import local
    from pathwayagent.core import stats
    genes = list(lib.genes[lib.default_universe(["HALLMARK", "KEGG"])][:3000])
    rng = np.random.default_rng(0)
    q = QueryInput("de", genes, raw_genes=genes, scores={g: float(s) for g, s in zip(genes, rng.normal(size=3000))})
    _, ctx = make_ctx([q], tools=["local_gsea"], databases=["HALLMARK", "KEGG"])
    seen = []

    def fake(sig, gsets, mn, mx, fresh=True, **k):
        seen.append(gsets)
        ids = list(gsets)
        p = np.linspace(0.001, 1, len(ids))
        return pd.DataFrame({"set_id": ids, "pval": p, "fdr": 0.0, "nes": 1.0, "geneset_size": 20,
                             "leading_edge": "Stat1,Irf7"})
    monkeypatch.setattr(stats, "gsea_blitz", fake)
    df, _ = local.LocalGSEA()._run(q, ctx)
    assert len(seen) == 1
    dbs = set(df["database"])
    assert dbs == {"HALLMARK", "KEGG"}
    in_sig = set(genes)
    assert all(all(g in in_sig for g in v) for v in seen[0].values())
    for db, d in df.groupby("database"):
        from pathwayagent.core.stats import bh
        assert np.allclose(d["padj"].to_numpy(), bh(d["pval"].to_numpy()))


# ───────────────────── open item 12: GSEA dot plot axis ─────────────────────

def test_gsea_dotplot_uses_nes_and_leading_edge(tmp_path, monkeypatch):
    from pathwayagent.viz import static as viz
    rows = [{"term_key": f"T{i}", "term_name": f"term {i}", "padj": 10 ** -(i + 1), "effect": e,
             "effect_type": "NES", "overlap": 150, "query_size": 12000, "hit_genes": "A;B;C"[: 2 * (i % 3) + 1]}
            for i, e in enumerate([2.1, -1.8, 1.5])]
    captured = {}
    monkeypatch.setattr(viz, "_save", lambda fig, path: captured.setdefault("fig", fig) and str(path))
    viz.tool_dotplot(pd.DataFrame(rows), "t", tmp_path / "x")
    ax = captured["fig"].axes[0]
    assert ax.get_xlabel().startswith("NES")
    xs = sorted(ax.collections[0].get_offsets()[:, 0])
    assert xs == [-1.8, 1.5, 2.1]
    lo, hi = ax.get_xlim()
    assert lo < 0 < hi


# ───────────────────── open item 14: web form fields ─────────────────────

def test_web_form_sends_pathways_of_interest_and_note():
    html = (ROOT / "pathwayagent" / "server" / "static" / "index.html").read_text()
    assert 'id="poi"' in html and 'id="note"' in html
    assert re.search(r"pathways_of_interest:\$\('poi'\)", html) and re.search(r"background_note:\$\('note'\)", html)


# ───────────────────── open item 15: nothing mapped is an error ─────────────────────

def test_cli_exits_1_when_no_gene_maps(tmp_path, lib):
    import subprocess
    import sys
    f = tmp_path / "junk.txt"
    f.write_text("NotAGene1\nNotAGene2\nNotAGene3\n")
    env = {**os.environ, "PYTHONPATH": str(ROOT)}
    p = subprocess.run([sys.executable, "-m", "pathwayagent", "run", str(f), "--organism", "mmusculus",
                        "--tools", "local_ora", "--db", "HALLMARK", "--out", str(tmp_path / "out")],
                       cwd=ROOT, env=env, capture_output=True, text=True, timeout=300)
    assert p.returncode == 1, p.stderr[-500:]
    assert "none of the input genes could be mapped" in p.stderr and "Traceback" not in p.stderr
    assert (tmp_path / "out" / "report.html").exists()


def test_version_is_1_1_0():
    import pathwayagent
    assert pathwayagent.__version__ == "1.1.0"
    toml = (ROOT / "pyproject.toml").read_text()
    assert 'version = "1.1.0"' in toml


# ───────────────────── found in the 1.1.0 smoke run: replicate note with a duplicated term ─────────────────────

def test_replicate_note_tolerates_a_term_listed_twice():
    from pathwayagent.pipeline import _replicate_note
    rows = []
    for tool, ps in (("local_ora", [0.01, 0.2, 0.5]), ("clusterprofiler", [0.01, 0.2, 0.5, 0.3])):
        keys = ["T1", "T2", "T3", "T2"][:len(ps)]          # clusterprofiler lists T2 twice
        rows += [{"tool": tool, "database": "GO_BP", "term_key": k, "pval": p} for k, p in zip(keys, ps)]
    note = _replicate_note(pd.DataFrame(rows), "clusterprofiler", "local_ora")
    assert "3 shared terms" in note and "0.0e+00" in note


# ───────────────────── found in the 1.1.0 smoke run: R tools and the user background ─────────────────────

def test_r_tools_send_only_list_genes_inside_the_background(lib, mapper, monkeypatch):
    from pathwayagent.adapters import rtools
    q, ctx, outside = _ctx_with_background(lib, mapper, IFN_GENES)
    sent = {}

    class FakeWorker:
        versions = {}

        def call(self, fn, args, timeout, holder=None):
            sent[fn] = list(args["genes"])
            return {}
    monkeypatch.setattr(rtools, "get_worker", lambda: FakeWorker())
    ctx.request.databases = ["HALLMARK", "GO_BP", "REACTOME"]
    for cls in (rtools.ClusterProfiler, rtools.ClusterProfilerGO, rtools.ReactomePA):
        cls()._run(q, ctx)
    assert set(sent) == {"enricher", "enrichgo", "reactomepa"}
    for fn, genes in sent.items():
        assert outside not in genes and set(genes) <= ctx.universe_symbols, fn
        assert "Stat1" in genes, fn


def test_replicate_note_says_when_p_values_differ():
    from pathwayagent.pipeline import _replicate_note
    rows = [{"tool": t, "database": "GO_BP", "term_key": "T1", "pval": p}
            for t, p in (("local_ora", 1e-6), ("clusterprofiler", 1e-3))]
    assert "DIFFER" in _replicate_note(pd.DataFrame(rows), "clusterprofiler", "local_ora")


def test_r_worker_pool_size(monkeypatch):
    from pathwayagent.adapters import rtools
    monkeypatch.setenv("PATHWAYAGENT_R_WORKERS", "3")
    assert rtools._n_workers() == 3
    monkeypatch.delenv("PATHWAYAGENT_R_WORKERS")
    assert 2 <= rtools._n_workers() <= 4
