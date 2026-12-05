"""
Regression tests for the errors recorded in debug_120126.txt (item numbers in the test names).
Each test fails on commit bf0b93b. All are offline; the ones that need the compiled mouse library
skip when it is absent, as the other unit tests do.
"""
import gc
import inspect
import logging
import os
import stat
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats as sps

from pathwayagent.core.inputs import InputError, parse_text
from pathwayagent.core.schema import AnalysisRequest, QueryInput, finalize_records

from conftest import ROOT, make_ctx, require_library

IFN = "HALLMARK:HALLMARK_INTERFERON_ALPHA_RESPONSE"


# ───────────────────────────── helpers ─────────────────────────────

def _stub_rscript(tmp_path: Path, probe: str, worker: str) -> str:
    """A fake Rscript: `probe` runs for the package probe (Rscript -e ...), `worker` for worker.R."""
    path = tmp_path / "Rscript"
    path.write_text("#!/bin/bash\n"
                    'for a in "$@"; do if [ "$a" = "-e" ]; then\n' + probe + "\nfi; done\n" + worker + "\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


PROBE_ALL_PRESENT = ('for p in jsonlite clusterProfiler fgsea ReactomePA GO.db AnnotationDbi org.Mm.eg.db '
                     'org.Hs.eg.db; do echo "@@PKG@@ $p TRUE"; done; exit 0')


@pytest.fixture
def use_rscript(monkeypatch):
    """Point the R adapters at another Rscript for one test and forget the cached probe."""
    from pathwayagent.adapters import rtools

    def _use(path: str):
        monkeypatch.setattr(rtools, "RSCRIPT", path)
        rtools._status.clear()
        return rtools
    yield _use
    rtools.shutdown_workers()
    rtools._status.clear()


def _cli(args, env_extra, timeout=300):
    env = {**os.environ, **env_extra, "PYTHONPATH": str(ROOT)}
    t0 = time.time()
    p = subprocess.run([sys.executable, "-m", "pathwayagent", *args], cwd=ROOT, env=env, capture_output=True,
                       text=True, timeout=timeout)
    return p, time.time() - t0


def _planted_signature(lib, n=3000, seed=1):
    rng = np.random.default_rng(seed)
    uni = lib.genes[lib.default_universe(["HALLMARK"])]
    members = lib.set_genes(lib.set_pos[IFN])
    genes = np.unique(np.concatenate([members, rng.choice(uni, n, replace=False)]))
    scores = rng.normal(size=len(genes)) + np.isin(genes, members) * 3.0
    return pd.Series(scores, index=genes)


def _rec(tool, key, pval, padj, k=5, K=50, n=100, N=10000, genes="A;B", name=None):
    return {"query": "q", "tool": tool, "method": "m", "family": "F1_ORA", "mode": "x", "database": "GO_BP",
            "term_id": key, "term_key": key, "term_name": name or key, "term_size": K, "query_size": n,
            "universe_size": N, "overlap": k, "pval": pval, "padj": padj, "padj_method": "BH", "effect": 3.0,
            "effect_type": "odds_ratio", "direction": 0, "hit_genes": genes, "rank": 1, "n_tested": 100}


# ───────────────────────────── item 1: local GSEA ─────────────────────────────

@pytest.mark.slow
def test_item01_gsea_blitz_runs_and_is_reproducible(lib):
    from pathwayagent.core import stats
    sig = _planted_signature(lib)
    gsets = {lib.sets["set_id"].iat[i]: lib.set_genes(i) for i in lib.db_rows(["HALLMARK"])}
    a = stats.gsea_blitz(sig, gsets, 10, 500)
    assert len(a) > 10
    assert a.sort_values("pval")["set_id"].iat[0] == IFN
    assert a.set_index("set_id").loc[IFN, "nes"] > 0
    b = stats.gsea_blitz(sig, gsets, 10, 500)
    cols = ["set_id", "es", "nes", "pval", "fdr"]
    pd.testing.assert_frame_equal(a.sort_values("set_id")[cols].reset_index(drop=True),
                                  b.sort_values("set_id")[cols].reset_index(drop=True))


# ───────────────────────────── item 2: unmapped genes in a ranked list ─────────────────────────────

def test_item02_scored_list_with_unmapped_gene_holds_only_strings(lib):
    from pathwayagent.pipeline import prepare
    genes = ["Stat1", "Notagene1", "Irf7", "Notagene2", "Isg15"]
    q = QueryInput("t", genes=list(genes), scores={g: float(5 - i) for i, g in enumerate(genes)},
                   raw_genes=list(genes))
    prepare(AnalysisRequest(queries=[q], organism="mmusculus", tools=["local_ora"]))
    assert q.genes == ["Stat1", "Irf7", "Isg15"]
    assert all(isinstance(g, str) for g in q.genes) and all(isinstance(g, str) for g in q.scores)
    assert list(q.scores) == ["Stat1", "Irf7", "Isg15"]
    assert "\r".join(q.genes)          # what the STRING and Reactome adapters do with the list


# ───────────────────────────── items 3, 15: R availability, startup failure, pipes ─────────────────────────────

def test_item03_rscript_that_cannot_run_is_skipped_quickly(lib, tmp_path, use_rscript):
    rtools = use_rscript(_stub_rscript(tmp_path, 'echo "Error: R installation is broken" >&2; exit 1',
                                       'echo "should not be started" >&2; exit 1'))
    q = QueryInput("m", ["Stat1", "Irf7", "Isg15"], raw_genes=["Stat1", "Irf7", "Isg15"])
    _, ctx = make_ctx([q], tools=("clusterprofiler",))
    t0 = time.time()
    res = rtools.ClusterProfiler().run(q, ctx)
    assert time.time() - t0 < 5
    assert res.status == "skipped" and "R installation is broken" in res.message
    assert not rtools.r_available()


def test_item03_missing_r_package_is_skipped_with_its_name(lib, tmp_path, use_rscript):
    probe = ('for p in jsonlite fgsea; do echo "@@PKG@@ $p TRUE"; done; '
             'for p in clusterProfiler ReactomePA GO.db AnnotationDbi org.Mm.eg.db org.Hs.eg.db; do '
             'echo "@@PKG@@ $p FALSE"; done; exit 0')
    rtools = use_rscript(_stub_rscript(tmp_path, probe, "exit 1"))
    q = QueryInput("m", ["Stat1", "Irf7", "Isg15"], raw_genes=["Stat1", "Irf7", "Isg15"])
    _, ctx = make_ctx([q], tools=("clusterprofiler", "reactomepa"))
    t0 = time.time()
    res = [cls().run(q, ctx) for cls in (rtools.ClusterProfiler, rtools.ReactomePA, rtools.ClusterProfilerGO)]
    assert time.time() - t0 < 5
    assert all(r.status == "skipped" for r in res), [(r.status, r.message) for r in res]
    assert all(r.message.startswith("R package clusterProfiler missing") for r in res)


def test_item03_optional_r_package_missing_is_skipped(lib, tmp_path, use_rscript):
    probe = ('for p in jsonlite fgsea clusterProfiler; do echo "@@PKG@@ $p TRUE"; done; '
             'for p in ReactomePA GO.db AnnotationDbi org.Mm.eg.db org.Hs.eg.db; do echo "@@PKG@@ $p FALSE"; done; '
             'exit 0')
    rtools = use_rscript(_stub_rscript(tmp_path, probe, "exit 1"))
    q = QueryInput("m", ["Stat1", "Irf7", "Isg15"], raw_genes=["Stat1", "Irf7", "Isg15"])
    _, ctx = make_ctx([q], tools=("reactomepa",))
    res = rtools.ReactomePA().run(q, ctx)
    assert res.status == "skipped" and res.message.startswith("R packages ReactomePA, org.Mm.eg.db missing")


def test_item03_item15_worker_that_dies_at_startup_reports_stderr_and_closes_pipes(lib, tmp_path, use_rscript):
    worker = 'echo "Error in library(clusterProfiler) : there is no package called clusterProfiler" >&2; exit 1'
    rtools = use_rscript(_stub_rscript(tmp_path, PROBE_ALL_PRESENT, worker))
    q = QueryInput("m", ["Stat1", "Irf7", "Isg15"], raw_genes=["Stat1", "Irf7", "Isg15"])
    _, ctx = make_ctx([q], tools=("clusterprofiler",))
    gc.collect()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        t0 = time.time()
        res = rtools.ClusterProfiler().run(q, ctx)
        took = time.time() - t0
        rtools.shutdown_workers()
        gc.collect()
    assert took < 5, took
    assert res.status == "error" and "there is no package called clusterProfiler" in res.message
    assert "exit code 1" in res.message
    assert not [w for w in caught if issubclass(w.category, ResourceWarning)], [str(w.message) for w in caught]


# ───────────────────────────── item 4: a hanging R worker must not keep the CLI alive ─────────────────────────────

@pytest.mark.slow
def test_item04_cli_returns_soon_after_the_deadline_when_r_hangs(lib, tmp_path):
    stub = _stub_rscript(tmp_path, PROBE_ALL_PRESENT, "exec sleep 600")
    genes = tmp_path / "genes.txt"
    genes.write_text("\n".join(["Stat1", "Stat2", "Irf7", "Irf9", "Isg15", "Ifit1", "Ifit2", "Ifit3", "Mx1", "Mx2",
                                "Oas1a", "Oas2", "Rsad2", "Usp18", "Ifih1", "Ifitm3", "Bst2", "Gbp2", "Cxcl10"]))
    p, took = _cli(["run", str(genes), "--tools", "local_ora,clusterprofiler", "--db", "HALLMARK", "--local-only",
                    "--deadline", "5", "--out", str(tmp_path / "out")], {"PATHWAYAGENT_RSCRIPT": stub}, timeout=200)
    assert p.returncode == 0, p.stderr[-2000:]
    assert "clusterprofiler" in p.stdout and "timeout" in p.stdout
    assert "done in" in p.stdout
    assert took < 45, f"the run took {took:.0f}s with a 5 s deadline"      # 90 s or more before the fix


# ───────────────────────────── items 6, 7: DE-table columns ─────────────────────────────

DE_LAYOUTS = {
    "padj_and_lfc_only": ("gene,padj,log2FoldChange\nA,1e-9,2\nB,1e-9,-2\nC,0.5,0.1\n", ["A", "C", "B"], "padj"),
    "basemean_first": ("gene,baseMean,log2FoldChange,padj\nA,100,2,1e-9\nB,5000,-2,1e-9\nC,10,0.1,0.5\n",
                       ["A", "C", "B"], "padj"),
    "deseq2_order": ("gene,baseMean,log2FoldChange,lfcSE,pvalue,padj\nA,100,2,0.1,1e-9,1e-8\nB,5000,-2,0.1,1e-9,1e-8\n"
                     "C,10,0.1,0.1,0.5,0.6\n", ["A", "C", "B"], "pvalue"),
    "limma": ("gene,logFC,AveExpr,t,P.Value,adj.P.Val\nA,2,5,9,1e-9,1e-8\nB,-2,5,-9,1e-9,1e-8\nC,0.1,5,0.3,0.5,0.6\n",
              ["A", "C", "B"], "'t'"),
    "stat_wins_over_lfc": ("gene,log2FoldChange,pvalue,stat\nA,2,1e-9,-5\nB,-2,1e-9,6\nC,0.1,0.5,0.2\n",
                           ["B", "C", "A"], "stat"),
    "lfc_only": ("gene,baseMean,log2FoldChange\nA,100,2\nB,5000,-2\nC,10,0.1\n", ["A", "C", "B"], "log2FoldChange"),
    "seurat_gene_last": ("p_val,avg_log2FC,pct.1,pct.2,p_val_adj,gene\n1e-9,2,0.5,0.1,1e-8,A\n1e-9,-2,0.5,0.1,1e-8,B\n"
                         "0.5,0.1,0.5,0.1,0.6,C\n", ["A", "C", "B"], "p_val"),
    "gene_score_no_header": ("A,2.5\nB,-1\nC,0.3\n", ["A", "C", "B"], "column 2"),
}


@pytest.mark.parametrize("layout", list(DE_LAYOUTS))
def test_item06_item07_de_table_is_ranked_by_the_right_column(layout):
    text, order, source = DE_LAYOUTS[layout]
    q, = parse_text(text)
    assert q.is_ranked and q.genes == order, (q.genes, q.score_source)
    assert source in q.score_source, q.score_source


def test_item06_adjusted_p_and_lfc_only_rankings_are_announced():
    q, = parse_text(DE_LAYOUTS["padj_and_lfc_only"][0])
    assert any("adjusted P" in n for n in q.notes)
    q, = parse_text(DE_LAYOUTS["lfc_only"][0])
    assert any("alone" in n for n in q.notes)
    q, = parse_text(DE_LAYOUTS["deseq2_order"][0])
    assert q.notes == []


def test_item06_p_value_alone_ranks_most_significant_first():
    q, = parse_text("gene,pvalue\nA,0.5\nB,1e-9\nC,0.01\n")
    assert q.genes == ["B", "C", "A"] and any("without a direction" in n for n in q.notes)


def test_item06_wide_table_without_a_recognised_column_is_rejected():
    with pytest.raises(InputError) as err:
        parse_text("gene,baseMean,lfcSE\nA,100,0.1\nB,5000,0.1\nC,10,0.1\n", name="tbl")
    assert "baseMean" in str(err.value) and "lfcSE" in str(err.value)


# ───────────────────────────── item 8: one line of genes ─────────────────────────────

@pytest.mark.parametrize("text", ["Tox,Tcf7,Pdcd1,Lag3", "Tox, Tcf7, Pdcd1, Lag3\n", "Tox\tTcf7\tPdcd1\tLag3",
                                  "Tox Tcf7 Pdcd1 Lag3", "Tox;Tcf7;Pdcd1;Lag3"])
def test_item08_one_line_of_genes_is_one_list(text):
    qs = parse_text(text)
    assert len(qs) == 1 and qs[0].genes == ["Tox", "Tcf7", "Pdcd1", "Lag3"] and not qs[0].is_ranked


# ───────────────────────────── item 9: empty input ─────────────────────────────

@pytest.mark.parametrize("text", ["", "\n\n", "gene\n", "Gene", "  \r\n"])
def test_item09_no_genes_gives_no_list(text):
    assert parse_text(text) == []


def test_item09_cli_says_no_genes_found(tmp_path):
    f = tmp_path / "empty.txt"
    f.write_text("")
    p, _ = _cli(["run", str(f), "--preset", "quick", "--local-only", "--out", str(tmp_path / "out")],
                {"PATHWAYAGENT_LIBRARY": str(tmp_path / "nolib")})
    assert p.returncode == 1
    assert f"No genes found in {f}" in p.stderr and "Traceback" not in p.stderr
    assert not (tmp_path / "out").exists()


# ───────────────────────────── item 10: missing library ─────────────────────────────

def test_item10_missing_library_is_one_line_not_a_traceback(tmp_path):
    f = tmp_path / "genes.txt"
    f.write_text("Stat1\nIrf7\nIsg15\n")
    (tmp_path / "nolib").mkdir()
    p, _ = _cli(["run", str(f), "--preset", "quick", "--local-only", "--out", str(tmp_path / "out")],
                {"PATHWAYAGENT_LIBRARY": str(tmp_path / "nolib")})
    assert p.returncode == 1
    assert "No compiled library for mmusculus" in p.stderr and "db build --organism mmusculus" in p.stderr
    assert "Traceback" not in p.stderr


# ───────────────────────────── item 11: nothing testable ─────────────────────────────

def _prepare(queries, **kw):
    from pathwayagent.pipeline import prepare
    require_library()
    return prepare(AnalysisRequest(queries=queries, organism="mmusculus", tools=["local_ora"], **kw))


def test_item11_warns_when_no_gene_of_a_list_maps():
    g = ["Notagene1", "Notagene2", "Notagene3"]
    _, warns = _prepare([QueryInput("unknown", list(g), raw_genes=list(g))])
    assert any("[unknown] none of the 3 input genes could be mapped" in w for w in warns), warns


def test_item11_warns_about_a_tiny_background():
    g = ["Stat1", "Irf7", "Isg15"]
    _, warns = _prepare([QueryInput("m", list(g), raw_genes=list(g))], universe=["Stat1", "Irf7", "Isg15", "Ifit1"])
    assert any("background has only 4 genes" in w for w in warns), warns


def test_item11_counts_list_genes_outside_the_background(lib):
    g = ["Stat1", "Irf7", "Isg15", "Ifit1", "Oas1a"]
    uni = [x for x in lib.genes[lib.default_universe(["HALLMARK"])][:500] if x not in ("Ifit1", "Oas1a")]
    _, warns = _prepare([QueryInput("m", list(g), raw_genes=list(g))], universe=uni + ["Stat1", "Irf7", "Isg15"])
    assert any("[m] 2 of 5 mapped genes are not in the background" in w for w in warns), warns


# ───────────────────────────── item 12: ORA on a genome-wide table ─────────────────────────────

def test_item12_ora_tools_are_skipped_on_a_genome_wide_ranked_table(lib):
    from pathwayagent.adapters import REGISTRY
    sig = _planted_signature(lib)
    q = QueryInput("de", list(sig.index), scores=sig.to_dict(), raw_genes=list(sig.index))
    _, ctx = make_ctx([q], databases=["HALLMARK", "GO_BP", "REACTOME"])
    for tool in ("local_ora", "enrichr", "gprofiler", "reactome", "string", "clusterprofiler", "clusterprofiler_go",
                 "reactomepa"):
        reason = REGISTRY[tool]().applicable(q, ctx)
        assert REGISTRY[tool].tests_whole_list, tool
        assert reason and reason.startswith("genome-wide ranked table"), (tool, reason)
    res = REGISTRY["local_ora"]().run(q, ctx)
    assert res.status == "skipped" and "selected gene list" in res.message
    for tool in ("local_mhg", "local_rank", "local_gsea", "gprofiler_ordered", "fgsea", "metascape"):
        assert not REGISTRY[tool].tests_whole_list, tool
    assert REGISTRY["local_rank"]().run(q, ctx).status == "ok"
    # a short ranked list (a module with scores) is still a gene list for ORA
    small = QueryInput("module", list(sig.index[:200]), scores=sig.iloc[:200].to_dict(), raw_genes=list(sig.index[:200]))
    _, ctx2 = make_ctx([small], databases=["HALLMARK"])
    assert REGISTRY["local_ora"]().run(small, ctx2).status in ("ok", "empty")


# ───────────────────────────── items 13, 14: figures ─────────────────────────────

def _themes(n=16):
    names = ["Regulation of small GTPase mediated signal transduction", "Negative regulation of cell population "
             "proliferation", "Response to endoplasmic reticulum stress and unfolded protein", "Cell cycle"]
    return pd.DataFrame({"theme_rank": np.arange(1, n + 1), "theme_name": [names[i % 4] for i in range(n)],
                         "member_keys": [f"GO:{i:07d}" for i in range(n)]})


def _records_for(themes, tool="local_ora"):
    return pd.DataFrame([_rec(tool, k, 1e-6, 1e-4) for k in themes["member_keys"]])


def test_item13_no_font_lookup_warning(tmp_path, caplog):
    from pathwayagent.viz import static as viz
    from matplotlib import font_manager
    assert viz.FONT in {f.name for f in font_manager.fontManager.ttflist}
    th = _themes(4)
    with caplog.at_level(logging.WARNING, logger="matplotlib.font_manager"):
        assert viz.theme_tool_squares(_records_for(th), th, ["local_ora"], "t", tmp_path / "f")
        assert viz.tool_dotplot(_records_for(th), "t", tmp_path / "g")
    assert not [r for r in caplog.records if "findfont" in r.getMessage()]


@pytest.mark.parametrize("font", ["package default", "DejaVu Sans"])
def test_item14_theme_tool_figure_with_one_tool_keeps_its_axes(tmp_path, monkeypatch, font):
    import matplotlib
    from pathwayagent.viz import static as viz
    th = _themes(16)
    rc = {}
    if font != "package default":
        rc = {"font.family": font, "mathtext.rm": font, "mathtext.it": f"{font}:italic", "mathtext.bf": f"{font}:bold",
              "mathtext.sf": font, "mathtext.cal": font}
        monkeypatch.setattr(viz, "CHAR_W", 0.58)
    with matplotlib.rc_context(rc), warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)           # "constrained_layout not applied ..." is a UserWarning
        png = viz.theme_tool_squares(_records_for(th), th, ["local_ora"], "module4: theme support across tools",
                                     tmp_path / "04_theme_tool")
    assert png and Path(png).stat().st_size > 0


# ───────────────────────────── item 17: the ROBUST rule that is coded ─────────────────────────────

def test_item17_robust_uses_capped_log_median_not_median_padj(lib):
    from pathwayagent.consensus.score import consensus
    from pathwayagent.report import writer
    recs = pd.DataFrame([_rec("t1", "GO:X", 0.001, 0.001), _rec("t2", "GO:X", 0.03, 0.03)])
    info = {t: {"family": "F1_ORA", "databases": ["GO_BP"]} for t in ("t1", "t2")}
    c = consensus(recs, info, lib).set_index("term_key").loc["GO:X"]
    assert c["median_padj"] == pytest.approx(0.0155) and c["median_padj"] > 0.01
    assert c["S_sig"] == pytest.approx((3 + -np.log10(0.03)) / 2 / 10, abs=1e-3) and c["S_sig"] >= 0.2
    assert c["tier_label"] == "ROBUST"
    # the three texts state this rule
    assert "padj <= 0.01" not in inspect.getsource(writer.methods_text)
    for doc in ("docs/consensus.md", "TUTORIAL.md"):
        assert "median adjusted P of 0.01" not in (ROOT / doc).read_text()


# ───────────────────────────── item 18: fragile theme instead of driver genes ─────────────────────────────

def test_item18_fragility_is_reported_per_theme_and_no_gene_is_called_a_driver():
    from pathwayagent.consensus.keygenes import key_genes, theme_fragility
    p_weak = sps.hypergeom.sf(3 - 1, 10000, 50, 100)        # 3 hits where 0.5 are expected
    p_strong = sps.hypergeom.sf(20 - 1, 10000, 50, 100)
    assert p_weak * 3 < 0.05 <= sps.hypergeom.sf(3 - 2, 10000, 50, 99) * 3
    recs = pd.DataFrame([
        _rec("local_ora", "GO:WEAK", p_weak, p_weak * 3, k=3, genes="A;B;C", name="weak term"),
        _rec("local_ora", "GO:WEAK2", 0.4, 0.8, k=1, genes="A", name="weak sibling"),
        _rec("local_ora", "GO:STRONG", p_strong, p_strong * 3, k=20, genes=";".join(f"G{i}" for i in range(20)),
             name="strong term"),
        _rec("enrichr", "GO:ONLYWEB", 1e-4, 1e-3, genes="X;Y", name="web only")])
    themes = pd.DataFrame({"theme_rank": [1, 2, 3], "theme_name": ["weak", "strong", "web"], "best_tier": [2, 1, 3],
                           "theme_score": [50.0, 80.0, 20.0],
                           "member_keys": ["GO:WEAK|GO:WEAK2", "GO:STRONG", "GO:ONLYWEB"]})
    out = theme_fragility(recs, themes)
    assert out["fragile"].tolist() == [True, False, False]
    assert out["best_local_term"].tolist() == ["weak term", "strong term", ""]
    q = QueryInput("q", ["A", "B", "C"])
    kg = key_genes(recs, pd.DataFrame(), out, q)
    assert len(kg) and "driver_of" not in kg.columns
    assert not kg["why"].str.contains("Driver").any()


# ───────────────────────────── item 19: profile ─────────────────────────────

def test_item19_pathways_of_interest_are_flagged_and_the_note_is_printed(lib):
    from pathwayagent.examples.interferon import GENES
    from pathwayagent.knowledge.profile import interest_hits
    from pathwayagent.pipeline import run_analysis
    from pathwayagent.report.writer import text_summary
    cons = pd.DataFrame({"term_key": ["a", "b"], "term_name": ["Interferon alpha response", "Cell cycle"]})
    assert interest_hits({"pathways_of_interest": ["INTERFERON"]}, cons) == ["a"]
    assert interest_hits({"pathways_of_interest": []}, cons) == [] and interest_hits(None, cons) == []
    profile = {"genes_of_interest": ["Stat1"], "pathways_of_interest": ["interferon"],
               "background": "synthetic profile note"}
    req = AnalysisRequest(queries=[QueryInput("ifn", list(GENES), raw_genes=list(GENES))], organism="mmusculus",
                          databases=["HALLMARK"], tools=["local_ora"], local_only=True, profile=profile)
    run = run_analysis(req, make_outputs=False)
    c = run.queries[0].consensus.set_index("term_name")
    flagged = c.index[c["pathway_of_interest"]].tolist()
    assert flagged and all("interferon" in n.lower() for n in flagged)
    assert not c.loc[[n for n in c.index if "interferon" not in n.lower()], "pathway_of_interest"].any()
    text = text_summary(run)
    assert "Project note (from the profile): synthetic profile note" in text
    assert "Pathways of interest (interferon)" in text


# ───────────────────────────── item 23: tools that ignore the background ─────────────────────────────

def test_item23_background_warning_names_the_tools_that_ignore_it(lib):
    from pathwayagent.adapters import REGISTRY
    from pathwayagent.pipeline import background_warning, run_analysis
    ignores = {t for t, cls in REGISTRY.items() if not cls.uses_user_universe}
    # 1.1.0: Enrichr (speedrichr) and STRING (background_string_identifiers) apply the background
    assert ignores == {"reactome", "metascape"}
    text = background_warning(["local_ora", "gprofiler", "enrichr", "string", "reactome", "metascape"])
    assert "metascape, reactome" in text
    assert not any(t in text for t in ("local_ora", "gprofiler", "enrichr", "string"))
    assert background_warning(["local_ora", "local_mhg", "gprofiler", "clusterprofiler", "fgsea",
                               "enrichr", "string"]) is None
    # a local-only run with a background has nothing to report
    g = ["Stat1", "Irf7", "Isg15", "Mx1", "Oas1a", "Ifit1", "Ifit3", "Usp18", "Rsad2", "Bst2"]
    uni = list(lib.genes[lib.default_universe(["HALLMARK"])])
    run = run_analysis(AnalysisRequest(queries=[QueryInput("m", list(g), raw_genes=list(g))], organism="mmusculus",
                                       databases=["HALLMARK"], tools=["local_ora"], universe=uni), make_outputs=False)
    assert run.tools_ignoring_universe == [] and not any("NOT applied" in w for w in run.warnings)


# ───────────────────────────── item 24: tools without a raw P ─────────────────────────────

def test_item24_missing_raw_p_stays_missing_and_ranks_follow_padj():
    rows = [dict(_rec("gprofiler", f"GO:{i}", None, p), rank=None, n_tested=None)
            for i, p in enumerate([0.2, 0.001, 0.04])]
    rows += [dict(_rec("local_ora", f"GO:{i}", p, min(1.0, p * 3)), rank=None, n_tested=None)
             for i, p in enumerate([0.03, 0.5, 0.002])]
    df = finalize_records(pd.DataFrame(rows))
    gp = df[df["tool"] == "gprofiler"]
    assert gp["pval"].isna().all()
    assert gp["rank"].tolist() == [3.0, 1.0, 2.0] and (gp["n_tested"] == 3).all()
    lo = df[df["tool"] == "local_ora"]
    assert lo["pval"].notna().all() and lo["rank"].tolist() == [2.0, 3.0, 1.0]


# ───────────────────────────── item 25: User-Agent ─────────────────────────────

def test_item25_user_agent_carries_the_package_version():
    import pathwayagent
    from pathwayagent.adapters import web
    assert web.UA == {"User-Agent": f"PathwayAgent/{pathwayagent.__version__}"}


# ───────────────────────────── item 26: scikit-learn ─────────────────────────────

def test_item26_landscape_build_without_scikit_learn_says_what_to_install(monkeypatch):
    from pathwayagent.db import landscape
    for name in [m for m in sys.modules if m == "sklearn" or m.startswith("sklearn.")]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.setitem(sys.modules, "sklearn", None)        # makes `import sklearn` raise ImportError
    with pytest.raises(ImportError) as err:
        landscape.build_landscape("mmusculus", "HALLMARK")
    assert "pathwayagent[landscape]" in str(err.value)
    assert 'landscape = ["scikit-learn"]' in (ROOT / "pyproject.toml").read_text()


# ───────────────────────────── found while verifying the fixes ─────────────────────────────

def test_malformed_table_is_an_input_error_not_a_parser_traceback():
    with pytest.raises(InputError) as err:
        parse_text("Gene,stat\nA,1.0\nB,2.0Notagene,3,4\nC,1\n")
    assert "comma-separated table" in str(err.value) and "line 3" in str(err.value)


def test_cache_write_failure_does_not_lose_the_answer(monkeypatch):
    import sqlite3
    from pathwayagent.core import cache

    def too_big(key, value):
        raise sqlite3.DataError("string or blob too big")
    monkeypatch.setattr(cache, "get", lambda key: None)
    monkeypatch.setattr(cache, "put", too_big)
    assert cache.cached("test", {"a": 1}, lambda: {"rows": [1, 2, 3]}) == ({"rows": [1, 2, 3]}, False)


def test_item26_run_explains_a_missing_landscape_figure(lib, tmp_path, monkeypatch):
    from pathwayagent.db import landscape
    from pathwayagent.examples.interferon import GENES
    from pathwayagent.pipeline import run_analysis
    monkeypatch.setattr(landscape, "LANDSCAPE_DBS", ("NO_SUCH_DATABASE",))     # as in a library built without maps
    req = AnalysisRequest(queries=[QueryInput("ifn", list(GENES), raw_genes=list(GENES))], organism="mmusculus",
                          databases=["HALLMARK"], tools=["local_ora"], local_only=True)
    run = run_analysis(req, outdir=tmp_path)
    assert any("Term-landscape figures" in w and "pathwayagent[landscape]" in w for w in run.warnings)
    assert "Term-landscape figures" in (tmp_path / "summary.txt").read_text()


def test_item03_worker_protocol_round_trip_with_a_stand_in_worker(lib, tmp_path, use_rscript):
    """Start, ready message, one request, one reply, stop: the Python side of the R worker protocol.
    The stand-in answers every request with an empty result, so no R is needed."""
    worker = ('echo \'@@JSON@@{"ready": true, "versions": {"R": "stand-in", "clusterProfiler": "9.9", "fgsea": "9.9"}}\'\n'
              'while read -r line; do echo \'@@JSON@@{"ok": true, "result": {}, "id": 1}\'; done')
    rtools = use_rscript(_stub_rscript(tmp_path, PROBE_ALL_PRESENT, worker))
    q = QueryInput("m", ["Stat1", "Irf7", "Isg15"], raw_genes=["Stat1", "Irf7", "Isg15"])
    _, ctx = make_ctx([q], tools=("clusterprofiler",))
    gc.collect()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        first = rtools.ClusterProfiler().run(q, ctx)
        second = rtools.ClusterProfiler().run(q, ctx)          # the same worker answers again
        running = [w for w in rtools._all_workers if w.proc is not None and w.proc.poll() is None]
        rtools.shutdown_workers()
        gc.collect()
    assert first.status == "empty" and second.status == "empty", (first.message, second.message)
    assert first.version == "clusterProfiler 9.9"
    assert len(running) >= 1 and all(w.proc is None for w in rtools._all_workers)
    assert not [w for w in caught if issubclass(w.category, ResourceWarning)], [str(w.message) for w in caught]
