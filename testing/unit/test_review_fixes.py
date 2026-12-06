"""Regression tests for the 2026-12-06 review: input shapes, list names and folders, the significance
level outside the consensus, the web upload, and the report (escaping, timings, note levels)."""
import io
import json
import re
import time

import pandas as pd
import pytest

from pathwayagent.core.inputs import InputError, parse_bytes, parse_text
from pathwayagent.core.schema import AdapterResult, AnalysisRequest, Note, QueryInput, assign_names, note_level

from conftest import EXAMPLES, require_library


def _genes(n=150):
    return [g for g in (EXAMPLES / "genels_ex_module4.txt").read_text().split() if g][:n]


# ───────────────────────────── input shapes ─────────────────────────────

@pytest.mark.parametrize("sep", ["\t", ","])
def test_r_write_table_with_row_names_is_a_de_table(sep):
    # write.table(res): the header has no name for the row-name column, so it is one field short
    rows = [("Tox", 10, 2.5, 1e-8), ("Pdcd1", 20, -1.5, 1e-4), ("Tcf7", 5, 0.2, 0.5)]
    text = sep.join(["baseMean", "log2FoldChange", "pvalue"]) + "\n" + \
        "\n".join(sep.join(str(x) for x in r) for r in rows)
    (q,) = parse_text(text, "de")
    assert q.is_ranked and set(q.genes) == {"Tox", "Pdcd1", "Tcf7"}
    assert q.genes[0] == "Tox" and q.genes[-1] == "Pdcd1"          # signed -log10 P
    assert "log2FoldChange" in q.score_source


def test_r_write_table_with_one_score_column():
    (q,) = parse_text('"stat"\n"Tox"\t3.5\n"Pdcd1"\t-2\n"Tcf7"\t1', "one")
    assert q.scores == {"Tox": 3.5, "Pdcd1": -2.0, "Tcf7": 1.0}


def test_one_line_of_numeric_ids_is_one_list():
    (q,) = parse_text("12345, 67890, 11111, 22222, 33333", "ids")
    assert q.genes == ["12345", "67890", "11111", "22222", "33333"] and not q.is_ranked
    (q,) = parse_text("12345\n67890\n11111", "ids")                 # one per line: as before
    assert q.genes == ["12345", "67890", "11111"]
    (q,) = parse_text("gene,stat\n12345,2.5\n67890,-1", "tab")      # IDs with a score column: still ranked
    assert q.scores == {"12345": 2.5, "67890": -1.0}


def test_a_repeated_gene_keeps_its_most_extreme_score():
    (q,) = parse_text("gene,stat\nTox,2\nTox,-9\nPdcd1,5", "d")
    assert q.scores == {"Tox": -9.0, "Pdcd1": 5.0}


def test_symbols_that_differ_only_in_case_keep_the_most_extreme_score(lib):
    from pathwayagent.pipeline import prepare
    (q,) = parse_text("gene,stat\nTox,-9\nTOX,2\nPdcd1,5\nTcf7,-3", "d")
    req = AnalysisRequest(queries=[q], organism="mmusculus", tools=["local_ora"])
    _, warnings = prepare(req)
    assert q.scores["Tox"] == -9.0 and q.genes[-1] == "Tox"
    assert any("most extreme score" in w for w in warnings)


def test_excel_bytes_are_read_as_a_workbook_and_garbage_is_refused():
    buf = io.BytesIO()
    pd.DataFrame({"gene": ["Tox", "Pdcd1", "Tcf7"]}).to_excel(buf, index=False)
    (q,) = parse_bytes(buf.getvalue(), "My List.XLSX")
    assert q.genes == ["Tox", "Pdcd1", "Tcf7"] and q.name == "My_List"
    with pytest.raises(InputError, match="Excel file cannot be read"):
        parse_bytes(b"not a workbook", "broken.xlsx")
    (q,) = parse_bytes("﻿Tox\nPdcd1\n".encode("utf-8"), "plain.txt")
    assert q.genes == ["Tox", "Pdcd1"]


# ───────────────────────────── list names and folders ─────────────────────────────

def test_assign_names_gives_every_list_its_own_name_and_folder():
    qs = [QueryInput(n, ["A"]) for n in ["dup", "dup", "up genes", "up_genes", "Up_Genes", "..", "", "dup_2"]]
    notes = assign_names(qs)
    names, folders = [q.name for q in qs], [q.folder for q in qs]
    assert names == ["dup", "dup_2", "up genes", "up_genes", "Up_Genes", "..", "list", "dup_2_2"]
    assert len({f.casefold() for f in folders}) == len(qs)            # distinct on a case-insensitive disk too
    assert all(f and f not in (".", "..") and "/" not in f for f in folders)
    assert folders[:4] == ["dup", "dup_2", "up_genes", "up_genes_2"]
    assert len(notes) == 2 and "'dup'" in notes[0]


def test_two_lists_with_one_name_keep_their_own_results(lib, tmp_path):
    from pathwayagent.pipeline import run_analysis
    g = _genes()
    a, b = g[:75], g[75:]
    req = AnalysisRequest(queries=[QueryInput("dup", a, raw_genes=a), QueryInput("dup", b, raw_genes=b),
                                   QueryInput("up genes", a, raw_genes=a), QueryInput("up_genes", b, raw_genes=b)],
                          organism="mmusculus", tools=["local_ora"], databases=["HALLMARK", "KEGG"], local_only=True)
    run = run_analysis(req, outdir=tmp_path)
    assert [qr.query.name for qr in run.queries] == ["dup", "dup_2", "up genes", "up_genes"]
    assert any("More than one list is named 'dup'" in w for w in run.warnings)
    for qr in run.queries:
        # each list was tested with its own genes, and its files hold its own rows
        assert set(qr.records["query"]) == {qr.query.name}
        disk = pd.read_csv(tmp_path / qr.query.folder / "tools" / "local_ora.tsv", sep="\t")
        assert set(disk["query"]) == {qr.query.name} and len(disk) == len(qr.records)
    r = [qr.records.set_index("term_key")["overlap"] for qr in run.queries]
    assert not r[0].equals(r[1]) and r[0].equals(r[2]) and r[1].equals(r[3])
    man = json.loads((tmp_path / "manifest.json").read_text())
    assert [q["folder"] for q in man["queries"]] == ["dup", "dup_2", "up_genes", "up_genes_2"]


# ───────────────────────────── alpha outside the consensus ─────────────────────────────

def test_tool_summary_counts_significant_terms_at_the_run_alpha():
    rec = pd.DataFrame({"padj": [0.01, 0.04, 0.1, 0.19, 0.5]})
    assert AdapterResult("t", "q", "ok", records=rec).summary()["n_significant"] == 2
    assert AdapterResult("t", "q", "ok", records=rec, alpha=0.2).summary()["n_significant"] == 4


def test_alpha_reaches_the_tool_table_and_the_figures(lib, tmp_path):
    from pathwayagent.pipeline import run_analysis
    g = _genes(40)
    req = AnalysisRequest(queries=[QueryInput("m4", g, raw_genes=g)], organism="mmusculus",
                          tools=["local_ora", "local_mhg"], local_only=True, alpha=0.2)
    events = []
    run = run_analysis(req, outdir=tmp_path, on_event=events.append)
    qr = run.queries[0]
    ora = next(r for r in qr.tool_results if r.tool == "local_ora")
    n = int((ora.records["padj"] < 0.2).sum())
    assert n > int((ora.records["padj"] < 0.05).sum())              # the two levels differ on this list
    assert ora.summary()["n_significant"] == n
    assert [e["n_significant"] for e in events if e["type"] == "tool_done" and e["tool"] == "local_ora"] == [n]
    assert f">{n}</td>" in (tmp_path / "report.html").read_text(encoding="utf-8")


def test_figures_use_the_alpha_they_are_given(tmp_path):
    from pathwayagent.viz import static as viz
    rec = pd.DataFrame({"tool": ["a", "a", "b", "b"], "term_key": ["x", "y", "x", "y"],
                        "padj": [0.10, 0.12, 0.11, 0.15]})
    assert viz.tool_overlap(rec, ["a", "b"], "t", tmp_path / "o") is None
    assert viz.tool_overlap(rec, ["a", "b"], "t", tmp_path / "o", alpha=0.2)
    themes = pd.DataFrame({"theme_rank": [1], "theme_name": ["X"], "member_keys": ["x|y"]})
    assert viz.theme_tool_squares(rec, themes, ["a", "b"], "t", tmp_path / "s") is None
    assert viz.theme_tool_squares(rec, themes, ["a", "b"], "t", tmp_path / "s", alpha=0.2)


# ───────────────────────────── figures ─────────────────────────────

def test_key_gene_panel_has_no_empty_row_or_column():
    from pathwayagent.viz.static import _gene_theme_panel
    kg = pd.DataFrame({"gene": ["A", "B", "C", "D"]})
    themes = pd.DataFrame({"theme_rank": [1, 2, 3, 4], "n_terms": [2, 2, 2, 2],
                           "gene_frequency": ["A:2;B:1", "Z:2", "B:2", "A:1"]})
    genes, th, F = _gene_theme_panel(kg, themes, n_genes=4, n_themes=2)
    assert genes["gene"].tolist() == ["A", "B"]                     # C and D are in none of the themes
    assert th["theme_rank"].tolist() == [1, 3]                      # T2 holds none of the genes; T4 is beyond n
    assert F.shape == (2, 2) and (F.sum(axis=0) > 0).all() and (F.sum(axis=1) > 0).all()


def test_network_numbers_the_top_terms_and_exports_them(tmp_path):
    from pathwayagent.viz.static import enrichment_map
    terms = pd.DataFrame({"term_key": list("abcd"), "term_name": ["Alpha", "Beta", "Gamma", "Delta"],
                          "padj": [1e-6, 1e-4, 1e-3, 1e-2], "size": [50, 60, 70, 80],
                          "hit_genes": ["g1;g2;g3", "g1;g2;g4", "g1;g2;g3;g4", "g9"],
                          "tier": [1, 2, 2, 3], "direction": 0, "score": [90, 70, 80, 30]})
    groups = [{"label": "T1 Alpha", "title": "T1 · 3 terms", "keys": ["a", "b", "c"]},
              {"label": "T2 Delta", "keys": ["d"]}]
    png, cy = enrichment_map(terms, groups, "map", tmp_path / "net")
    assert png and (tmp_path / "net.pdf").exists()
    top = {n["data"]["id"]: n["data"]["top"] for n in cy["nodes"]}
    assert top == {"a": 1, "c": 2, "b": 0, "d": 1}                  # by score; a single-term theme is its own top


# ───────────────────────────── report ─────────────────────────────

def test_notes_have_levels_and_stay_strings():
    n = Note("fine", "info")
    assert isinstance(n, str) and n == "fine" and json.dumps([n]) == '["fine"]'
    assert note_level(n) == "info" and note_level("plain text") == "warning"
    from pathwayagent.report.html import notes_html
    out = notes_html([n, "careful", Note("broken", "error")])
    assert '<div class="err">broken</div>' in out and '<div class="warn">careful</div>' in out
    assert re.search(r'<details class="info"><summary>1 note on how this run.*<li>fine</li>', out)


def test_messages_about_one_list_are_separated_from_run_messages():
    from pathwayagent.core.schema import split_notes
    msgs = [Note("[up] 2/100 input genes could not be mapped", "info"), "[up genes] half of the genes are gone",
            "No background supplied", "[other] not a list of this run"]
    general, per = split_notes(msgs, ["up", "up genes"])
    assert [str(m) for m in general] == ["No background supplied", "[other] not a list of this run"]
    assert per["up"] == ["2/100 input genes could not be mapped"] and note_level(per["up"][0]) == "info"
    assert per["up genes"] == ["half of the genes are gone"] and note_level(per["up genes"][0]) == "warning"


def test_a_few_unmapped_genes_are_a_note_and_many_are_a_warning(lib):
    from pathwayagent.pipeline import prepare
    g = _genes(60)
    few, many = QueryInput("few", g + ["NotAGene1"], raw_genes=g + ["NotAGene1"]), \
        QueryInput("many", g[:5] + [f"NotAGene{i}" for i in range(5)], raw_genes=g[:5] + [f"NotAGene{i}" for i in range(5)])
    _, warnings = prepare(AnalysisRequest(queries=[few, many], organism="mmusculus", tools=["local_ora"]))
    level = {str(w).split("]")[0][1:]: note_level(w) for w in warnings if "could not be mapped" in w}
    assert level == {"few": "info", "many": "warning"}


def test_replicate_note_is_good_news_only_when_the_p_values_agree():
    from pathwayagent.pipeline import _replicate_note
    def rec(p_ref, p_rep):
        return pd.DataFrame({"tool": ["local_ora", "clusterprofiler"], "database": "KEGG", "term_key": "k",
                             "pval": [p_ref, p_rep]})
    assert note_level(_replicate_note(rec(1e-5, 1e-5), "clusterprofiler", "local_ora")) == "info"
    assert note_level(_replicate_note(rec(1e-5, 1e-3), "clusterprofiler", "local_ora")) == "warning"


def test_term_names_cannot_break_out_of_the_report_script():
    from pathwayagent.report.html import NET_JS, script_json
    nasty = [{"nodes": [{"data": {"label": "x</script><script>alert(1)</script><!--", "theme": "a&b"}}]}]
    text = script_json(nasty)
    assert "<" not in text and ">" not in text and "&" not in text
    assert json.loads(text) == nasty
    assert "innerHTML" not in NET_JS                                # the tooltip is built with textContent


def test_report_is_self_contained_and_prints_the_true_total(lib, tmp_path):
    from pathwayagent.pipeline import run_analysis
    g = _genes()
    req = AnalysisRequest(queries=[QueryInput("m4", g, raw_genes=g)], organism="mmusculus",
                          tools=["local_ora", "local_mhg"], local_only=True)
    run = run_analysis(req, outdir=tmp_path)
    html_ = (tmp_path / "report.html").read_text(encoding="utf-8")
    man = json.loads((tmp_path / "manifest.json").read_text())
    t = man["timings"]
    assert t["total_s"] >= t["tools_s"] + t["outputs_s"] and t["outputs_s"] > 0
    assert f"{t['total_s']} s (tools {t['tools_s']} s)" in html_
    assert f"'total_s': {t['total_s']}" in (tmp_path / "summary.txt").read_text(encoding="utf-8")
    assert "<script src=" not in html_ and "cdnjs" not in html_      # the network viewer is in the page
    assert 'class="net" data-i="0"' in html_ and "Key findings" in html_
    assert 'placeholder="Filter rows' in html_ and "data-tier=" in html_
    assert "Key findings:" in (tmp_path / "summary.txt").read_text(encoding="utf-8")
    assert {n["level"] for n in man["notes"]} <= {"info", "warning", "error"}
    assert run.queries[0].figures.get("_cy", {}).get("nodes")


def test_key_findings_say_when_nothing_is_significant():
    from pathwayagent.pipeline import QueryResult
    from pathwayagent.report.findings import key_findings, tool_problems
    qr = QueryResult(QueryInput("q", ["A"]), [AdapterResult("local_ora", "q", "empty"),
                                              AdapterResult("enrichr", "q", "timeout", "no answer"),
                                              AdapterResult("fgsea", "q", "skipped", "needs a ranked list")])
    (f,) = key_findings(qr, 0.1)
    assert f["kind"] == "none" and "adjusted P < 0.1" in f["text"] and "2 tool(s)" in f["text"]
    assert "enrichr (timeout)" in tool_problems(qr) and "fgsea" not in tool_problems(qr)


# ───────────────────────────── web app ─────────────────────────────

@pytest.fixture
def client():
    require_library()
    from fastapi.testclient import TestClient
    from pathwayagent.server.app import app
    return TestClient(app)


def _wait(client, job_id, seconds=120):
    for _ in range(int(seconds / 0.25)):
        job = client.get(f"/api/v1/jobs/{job_id}").json()
        if job["status"] in ("done", "error"):
            return job
        time.sleep(0.25)
    raise AssertionError("job did not finish")


def test_excel_upload_runs_on_the_genes_in_the_workbook(client):
    g = _genes(60)
    buf = io.BytesIO()
    pd.DataFrame({"gene": g}).to_excel(buf, index=False)
    params = {"tools": ["local_ora"], "databases": ["HALLMARK"], "local_only": True, "organism": "mmusculus"}
    r = client.post("/api/v1/jobs/upload", files={"file": ("mylist.xlsx", buf.getvalue())},
                    data={"params": json.dumps(params)})
    assert r.status_code == 200, r.text
    job = _wait(client, r.json()["job_id"])
    assert job["status"] == "done", job.get("error")
    (q,) = job["result"]["queries"]
    assert q["name"] == "mylist" and q["n_input"] == 60 and q["n_genes"] >= 55
    assert q["findings"] and "results.xlsx" in q["downloads"]
    assert all(n["level"] in ("info", "warning", "error") for n in job["result"]["notes"])
    bad = client.post("/api/v1/jobs/upload", files={"file": ("broken.xlsx", b"not a workbook")},
                      data={"params": json.dumps(params)})
    assert bad.status_code == 400 and "Excel file cannot be read" in bad.json()["detail"]


def test_empty_tool_or_database_selection_is_refused():
    from fastapi import HTTPException
    from pathwayagent.config import PRESETS
    from pathwayagent.server.app import JobIn, _build_request
    assert _build_request(JobIn(text="Tox\nPdcd1")).tools == PRESETS["standard"]        # omitted: the preset
    for kw, word in (({"tools": []}, "No tool selected"), ({"databases": []}, "No database selected"),
                     ({"alpha": 0}, "alpha")):
        with pytest.raises(HTTPException) as exc:
            _build_request(JobIn(text="Tox\nPdcd1", **kw))
        assert exc.value.status_code == 400 and word in exc.value.detail


def test_preview_says_how_the_input_is_read(client):
    r = client.post("/api/v1/preview", json={"text": "gene,stat\nTox,3\nPdcd1,-2\nTcf7,1", "name": "de"}).json()
    assert r["lists"] == [{"name": "de", "n_genes": 3, "ranked": True, "ranked_by": "statistic column 'stat'",
                           "notes": [], "first_genes": ["Tox", "Tcf7", "Pdcd1"]}]
    r = client.post("/api/v1/preview", json={"text": "up\tdown\nTox\tTcf7\nPdcd1\tIl7r"}).json()
    assert [(l["name"], l["n_genes"]) for l in r["lists"]] == [("up", 2), ("down", 2)]
    bad = client.post("/api/v1/preview", json={"text": "g\ta\tb\nTox\t1\t2\nPdcd1\t3\t4"})
    assert bad.status_code == 400 and "cannot choose a ranking column" in bad.json()["detail"]
    opts = client.get("/api/v1/options").json()
    assert opts["tools"]["local_ora"]["label"] == "Local ORA"


def test_event_stream_resumes_after_the_last_event_id(client):
    from pathwayagent.server.app import JOBS
    JOBS["resume01"] = {"id": "resume01", "status": "done", "started": time.time(), "result": None,
                        "events": [{"type": "stage", "stage": f"s{i}"} for i in range(4)]}
    try:
        full = client.get("/api/v1/jobs/resume01/events").text
        rest = client.get("/api/v1/jobs/resume01/events", headers={"Last-Event-ID": "1"}).text
    finally:
        JOBS.pop("resume01", None)
    assert re.findall(r"^id: (\d+)$", full, flags=re.M) == ["0", "1", "2", "3"]
    assert re.findall(r"^id: (\d+)$", rest, flags=re.M) == ["2", "3"] and '"finished"' in rest


def test_finished_jobs_are_pruned():
    from pathwayagent.server import app as srv
    keep = dict(srv.JOBS)
    try:
        srv.JOBS.clear()
        for i in range(srv.MAX_FINISHED_JOBS + 5):
            srv.JOBS[f"j{i}"] = {"id": f"j{i}", "status": "done", "started": float(i), "events": []}
        srv.JOBS["live"] = {"id": "live", "status": "running", "started": 0.0, "events": []}
        srv._prune_jobs()
        assert len(srv.JOBS) == srv.MAX_FINISHED_JOBS + 1 and "live" in srv.JOBS
        assert "j0" not in srv.JOBS and "j4" not in srv.JOBS and "j5" in srv.JOBS
    finally:
        srv.JOBS.clear()
        srv.JOBS.update(keep)
