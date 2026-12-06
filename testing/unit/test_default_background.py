"""Default background = protein-coding genes of the organism (no --universe)."""
import pandas as pd

from pathwayagent.config import PROTEIN_CODING_TYPES
from pathwayagent.core.schema import AnalysisRequest, QueryInput
from pathwayagent.pipeline import prepare, universe_source

IFN = ["Stat1", "Irf7", "Isg15", "Mx1", "Oas1a", "Ifit1", "Ifit3", "Usp18", "Rsad2", "Bst2"]


def _req(genes, **kw):
    return AnalysisRequest(queries=[QueryInput("m", list(genes), raw_genes=list(genes))], organism="mmusculus",
                           tools=["local_ora"], **kw)


def test_default_background_is_protein_coding(lib):
    table = pd.read_parquet(lib.path / "genes.parquet")
    ftype = dict(zip(table["symbol"], table["feature_type"]))
    ctx, warnings = prepare(_req(IFN))
    assert ctx.universe_kind == "protein_coding" and not ctx.user_universe and ctx.explicit_universe
    assert 15000 < len(ctx.universe_idx) < 30000
    assert all(ftype[g] in PROTEIN_CODING_TYPES["mmusculus"] for g in ctx.universe_symbols)
    n_pc = int(table["feature_type"].isin(PROTEIN_CODING_TYPES["mmusculus"]).sum())
    assert len(ctx.universe_symbols) == n_pc          # every protein-coding gene, annotated in a set or not
    assert "Mx1" in ctx.universe_symbols              # polymorphic pseudogene, kept
    assert "protein-coding genes of the mouse genome annotation (MGI)" in " ".join(warnings)
    assert universe_source(ctx) == "protein-coding genes of the mouse genome annotation (MGI)"


def test_non_coding_list_genes_are_reported_and_not_tested(lib):
    table = pd.read_parquet(lib.path / "genes.parquet")
    annotated = set(lib.genes[lib.annotated_genes(["GO_BP"])])
    lnc = [s for s, t in zip(table["symbol"], table["feature_type"]) if t == "lncRNA gene" and s in annotated][:3]
    assert lnc, "no annotated lncRNA gene in this library"
    ctx, warnings = prepare(_req(IFN + lnc, databases=["GO_BP"]))
    assert not set(lnc) & ctx.universe_symbols
    assert any(f"{len(lnc)} of {len(IFN) + len(lnc)} mapped genes are not protein-coding" in w for w in warnings)
    from pathwayagent.adapters import REGISTRY
    res = REGISTRY["local_ora"]().run(ctx.request.queries[0], ctx)
    ctx0, _ = prepare(_req(IFN, databases=["GO_BP"]))
    ref = REGISTRY["local_ora"]().run(ctx0.request.queries[0], ctx0)
    # the list with the lncRNA genes is tested exactly as the list without them
    assert res.status == "ok" and set(res.records["query_size"]) == set(ref.records["query_size"])
    assert len(res.records) == len(ref.records)
    assert not set(lnc) & {g for hits in res.records["hit_genes"] for g in hits}


def test_user_background_still_wins(lib):
    uni = list(lib.genes[lib.annotated_genes(["HALLMARK"])])
    ctx, warnings = prepare(_req(IFN, universe=uni))
    assert ctx.universe_kind == "user" and ctx.user_universe
    assert universe_source(ctx) == "user-supplied"
    assert not any("protein-coding" in w for w in warnings)


def test_library_without_feature_types_falls_back(lib, monkeypatch):
    import numpy as np
    monkeypatch.setattr(type(lib), "protein_coding_genes", lambda self: np.array([], dtype=int))
    ctx, warnings = prepare(_req(IFN, databases=["HALLMARK"]))
    assert ctx.universe_kind == "annotated" and not ctx.explicit_universe
    assert set(ctx.universe_idx) == set(lib.annotated_genes(["HALLMARK"]))
    assert universe_source(ctx) == "annotated genes of selected databases"
