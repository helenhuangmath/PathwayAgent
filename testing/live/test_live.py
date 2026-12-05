"""
Live tests against external services + end-to-end runs on the Example gene lists.
Regression tests for the bugs found in the CS_pathway_agent prototype (design §2).
Run with:  pytest -m live
"""
import json
import time

import pytest

from pathwayagent.adapters import REGISTRY
from pathwayagent.core.inputs import parse_file

from conftest import make_ctx

pytestmark = pytest.mark.live


@pytest.fixture(scope="module")
def module4(examples):
    q, = parse_file(examples / "genels_ex_module4.txt")
    req, ctx = make_ctx([q])
    return q, ctx


def test_gprofiler_hits_are_gene_symbols(module4):          # bug B2
    q, ctx = module4
    r = REGISTRY["gprofiler"]().run(q, ctx)
    assert r.status == "ok", r.message
    genes = set(q.genes)
    hits = {g for h in r.records["hit_genes"] for g in h.split(";") if g}
    assert hits and hits <= genes
    assert not hits & {"IEA", "ISS", "IDA", "IBA", "TAS"}
    # overlap equals number of hit genes
    ok = r.records["overlap"] == r.records["hit_genes"].str.split(";").apply(len)
    assert ok.mean() > 0.95


def test_gprofiler_returns_non_significant_terms(module4):  # bug B8
    q, ctx = module4
    r = REGISTRY["gprofiler"]().run(q, ctx)
    assert (r.records["padj"] >= 0.05).sum() > 100


def test_reactome_returns_found_genes(module4):             # bug B5
    q, ctx = module4
    r = REGISTRY["reactome"]().run(q, ctx)
    assert r.status == "ok", r.message
    assert (r.records["hit_genes"].str.len() > 0).mean() > 0.9


def test_enrichr_terms_map_to_library(module4):             # bug B9
    q, ctx = module4
    r = REGISTRY["enrichr"]().run(q, ctx)
    assert r.status == "ok", r.message
    rec = r.records
    lib_keys = set(ctx.library.sets["term_key"])
    for db in ("GO_BP", "HALLMARK", "REACTOME", "KEGG"):
        sub = rec[rec["database"] == db]
        frac = sub["term_key"].isin(lib_keys).mean()
        assert frac > 0.6, (db, frac)


def test_string_adapter(module4):
    q, ctx = module4
    r = REGISTRY["string"]().run(q, ctx)
    assert r.status == "ok", r.message
    assert r.records["term_key"].str.startswith("GO:").any()


@pytest.mark.slow
@pytest.mark.parametrize("fname", ["genels_ex_module123.txt", "genels_ex_module4.txt",
                                   "genels_ex_module4_wStat.csv", "genels_ex_module6.csv"])
def test_examples_end_to_end(examples, tmp_path, fname):
    from pathwayagent.config import PRESETS
    from pathwayagent.core.schema import AnalysisRequest
    from pathwayagent.pipeline import run_analysis
    qs = parse_file(examples / fname)
    t0 = time.time()
    run = run_analysis(AnalysisRequest(queries=qs, organism="auto", tools=PRESETS["standard"]), outdir=tmp_path)
    assert time.time() - t0 < 120
    assert (tmp_path / "report.html").exists() and (tmp_path / "summary.txt").exists()
    man = json.loads((tmp_path / "manifest.json").read_text())
    assert man["organism"] == "mmusculus"
    for qr in run.queries:
        st = {r.tool: r.status for r in qr.tool_results}
        assert st["local_ora"] == "ok"
        assert sum(s == "ok" for s in st.values()) >= 4, st
        assert not any(s == "error" for s in st.values()), [(r.tool, r.message) for r in qr.tool_results]
        assert len(qr.consensus) and (qr.consensus["tier"] > 0).any()
        _assert_no_unexplained_timeout(qr)          # added: a timeout needs an unreachable service to explain it


def test_server_job_roundtrip(examples):
    from fastapi.testclient import TestClient
    from pathwayagent.server.app import app
    c = TestClient(app)
    assert c.get("/api/v1/health").json()["ok"]
    opts = c.get("/api/v1/options").json()
    assert "local_ora" in opts["tools"]
    text = (examples / "genels_ex_module4.txt").read_text()
    jid = c.post("/api/v1/jobs", json={"text": text, "name": "m4", "tools": ["local_ora", "enrichr"],
                                       "databases": ["HALLMARK", "GO_BP"]}).json()["job_id"]
    for _ in range(240):
        j = c.get(f"/api/v1/jobs/{jid}").json()
        if j["status"] in ("done", "error"):
            break
        time.sleep(0.5)
    assert j["status"] == "done", j.get("error")
    q = j["result"]["queries"][0]
    assert q["consensus"] and q["figures"].get("consensus_bar")
    assert c.get(q["figures"]["consensus_bar"]).status_code == 200
    assert c.get(j["result"]["report"]).status_code == 200


# ───────────── added with debug_120126.txt (items 1, 2, 3, 12, 16) ─────────────

_SERVICE = {"enrichr": "https://maayanlab.cloud/Enrichr/datasetStatistics", "gprofiler": "https://biit.cs.ut.ee/gprofiler/",
            "gprofiler_ordered": "https://biit.cs.ut.ee/gprofiler/", "reactome": "https://reactome.org/AnalysisService/database/version",
            "string": "https://string-db.org/api/json/version"}


def _unreachable(tool: str) -> bool:
    import requests
    try:
        return requests.get(_SERVICE[tool], timeout=20, headers={"User-Agent": "PathwayAgent-test"}).status_code >= 500
    except requests.RequestException:
        return True


def _assert_no_unexplained_timeout(qr):
    """A tool may be 'timeout' only when it is a web tool whose service cannot be reached."""
    for r in qr.tool_results:
        if r.status == "timeout":
            assert r.tool in _SERVICE and _unreachable(r.tool), (r.tool, r.status, r.message)


def _run(queries, tmp_path, tools, deadline_s=60.0):
    from pathwayagent.core.schema import AnalysisRequest
    from pathwayagent.pipeline import run_analysis
    return run_analysis(AnalysisRequest(queries=queries, organism="auto", tools=tools, deadline_s=deadline_s),
                        outdir=tmp_path)


@pytest.mark.slow
def test_ranked_module_with_unmapped_genes_end_to_end(examples, tmp_path):
    """A scored list holding unmapped genes: every web tool must still answer (errors 2 and 16)."""
    from pathwayagent.config import PRESETS
    q, = parse_file(examples / "genels_ex_module4_wStat.csv")
    for i, g in enumerate(("Notagene1", "Notagene2", "Notagene3")):
        q.genes.insert(50 * i, g)
        q.raw_genes.insert(50 * i, g)
        q.scores[g] = 4.0 - i
    run = _run([q], tmp_path, PRESETS["standard"])
    qr = run.queries[0]
    st = {r.tool: (r.status, r.message) for r in qr.tool_results}
    assert all(isinstance(g, str) for g in qr.query.genes) and "Notagene1" not in qr.query.genes
    assert not any(s == "error" for s, _ in st.values()), st
    _assert_no_unexplained_timeout(qr)
    for tool in ("enrichr", "gprofiler", "reactome", "string"):
        assert st[tool][0] in ("ok", "timeout"), (tool, st[tool])
    assert st["local_ora"][0] == "ok" and st["local_mhg"][0] == "ok"
    for tool in ("clusterprofiler", "fgsea"):          # R: either it runs or the reason is stated at once
        assert st[tool][0] in ("ok", "empty", "skipped"), (tool, st[tool])


@pytest.mark.slow
def test_genome_wide_ranked_table_end_to_end(tmp_path):
    """A genome-wide ranked table with unmapped genes: the GSEA family runs, ORA tools say why they do not
    (errors 1, 2, 3, 12 and 16)."""
    import numpy as np
    from conftest import require_library
    from pathwayagent.config import PRESETS
    from pathwayagent.core.library import get_library
    from pathwayagent.core.schema import QueryInput
    require_library()
    lib = get_library("mmusculus")
    rng = np.random.default_rng(1)
    annotated = lib.genes[lib.default_universe(["HALLMARK", "KEGG", "REACTOME"])]
    genes = list(rng.choice(annotated, 6000, replace=False))
    members = set(lib.set_genes(lib.set_pos["HALLMARK:HALLMARK_INTERFERON_ALPHA_RESPONSE"]))
    scores = {g: float(rng.normal() + (3.0 if g in members else 0.0)) for g in genes}
    for i in range(20):
        scores[f"Notagene{i}"] = float(rng.normal())
    q = QueryInput("de_table", genes=list(scores), scores=scores, raw_genes=list(scores))
    run = _run([q], tmp_path, PRESETS["standard"], deadline_s=300.0)
    qr = run.queries[0]
    st = {r.tool: (r.status, r.message) for r in qr.tool_results}
    assert all(isinstance(g, str) for g in qr.query.genes)
    assert not any(s == "error" for s, _ in st.values()), st
    _assert_no_unexplained_timeout(qr)
    assert st["local_gsea"][0] == "ok" and st["local_rank"][0] == "ok" and st["local_mhg"][0] == "ok", st
    for tool in ("local_ora", "enrichr", "gprofiler", "reactome", "string", "clusterprofiler"):
        assert st[tool][0] == "skipped", (tool, st[tool])
    assert st["local_ora"][1].startswith("genome-wide ranked table")
    assert st["fgsea"][0] in ("ok", "empty", "skipped"), st["fgsea"]
    gsea = qr.records[qr.records["tool"] == "local_gsea"].sort_values("pval")
    assert "interferon" in gsea["term_name"].iat[0].lower()
    c = qr.consensus
    assert len(c) and (c["tier"] > 0).any()
    assert (tmp_path / "report.html").exists() and "over-representation tools were not run" in \
        (tmp_path / "methods.txt").read_text()
