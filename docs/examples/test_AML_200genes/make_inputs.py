"""Build the inputs of the AML tutorial (tutorial_aml.md).

    python make_inputs.py            # writes inputs/ next to this file

Needs the human library (python -m pathwayagent db build --organism hsapiens): the gene table of the
library is used to check every symbol and to draw the simulated genome-wide table.

What is real and what is simulated
  aml_gene_pool.tsv            real: a hand-curated pool of genes tied to acute myeloid leukaemia (AML) in the
                               literature, in five categories
  aml_200genes.txt             real genes: 200 drawn at random from the pool (fixed seed)
  aml_200genes_scored.csv      the same 200 genes with a SIMULATED priority score (category weight + noise)
  aml_simulated_de_table.csv   SIMULATED differential-expression table for every protein-coding gene; the
                               200 genes are shifted upwards, all other genes are noise
  aml_background.txt           SIMULATED "detected genes" background: the 200 genes + 11,800 random
                               protein-coding genes
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from pathwayagent.config import PROTEIN_CODING_TYPES
from pathwayagent.core.library import get_library

SEED = 20261205
N_GENES = 200
OUT = Path(__file__).resolve().parent / "inputs"

# category -> (weight used by the simulated priority score, genes)
POOL = {
    "recurrent_mutation": (4.0, """
        NPM1 FLT3 DNMT3A IDH1 IDH2 TET2 RUNX1 TP53 NRAS KRAS CEBPA WT1 ASXL1 PTPN11 KIT U2AF1 SRSF2 SF3B1 ZRSR2
        STAG2 RAD21 SMC1A SMC3 EZH2 BCOR BCORL1 PHF6 KMT2A GATA2 CBL NF1 JAK2 CSF3R SETBP1 ETV6 DDX41 PPM1D CALR
        MPL KDM6A CUX1 IKZF1 SETD2 EP300 CREBBP ASXL2 ZBTB7A MYC CCND2 BRAF RIT1 SH2B3 GNB1 ANKRD26 CHEK2 ATM
        NOTCH1 FBXW7 PRPF8 SUZ12 EED CBLB CTCF KMT2C KMT2D SAMD9 SAMD9L ERCC6L2"""),
    "fusion_partner": (3.0, """
        PML RARA RUNX1T1 CBFB MYH11 MLLT3 MLLT10 MLLT1 AFDN ELL AFF1 DEK NUP214 NUP98 NSD1 MECOM KAT6A BCR ABL1
        RBM15 MRTFA PICALM CBFA2T3 GLIS2 FUS ERG ZBTB16 STAT5B TET1 SEPTIN9 SEPTIN6 MLLT6 MLLT11 EPS15 KDM5A MNX1
        PRDM16 TBL1XR1 IRF2BP2 NUMA1 BCL11B SET"""),
    "transcription_program": (2.5, """
        HOXA9 HOXA10 HOXA7 HOXA5 HOXA6 HOXA11 HOXB3 HOXB4 HOXB5 HOXB6 MEIS1 PBX3 PBX1 MEF2C MYB SPI1 CEBPB CEBPE
        CEBPD GFI1 GFI1B IRF8 LMO2 TAL1 LYL1 HHEX FLI1 GATA1 NFE2 KLF4 EGR1 MN1 BAALC SOX4 HLX ID1 TCF4 ZEB2 SATB1
        FOXO3 STAT3 STAT5A MYCN BMI1 HMGA2 LIN28B SALL4 IKZF2 RUNX2 RUNX3 CDX2 HOPX NFIX HLF MSI2"""),
    "stem_cell_or_marker": (2.0, """
        DNMT3B ZBTB46 NYNRIN ARHGAP22 LAPTM4B MMRN1 DPYSL3 CDK6 CPXM1 SOCS2 SMIM24 EMP1 BEX3 CD34 AKR1C3 ADGRG1
        PROM1 CD38 THY1 ALDH1A1 ABCB1 ABCG2 CD99 IL1RAP HAVCR2 CD47 CD96 CLEC12A IL3RA CD33 CD44 CXCR4 CD200 CD7
        SPINK2 ANGPT1 GUCY1A1 MPO ELANE AZU1 PRTN3 CTSG LYZ CD14 CD68 ITGAM FCGR1A CD19 NCAM1 CD4 ANPEP CSF2RA
        CSF2RB LILRB4 CD70 CD27 FOLR2 CD244 PTPRC"""),
    "signaling_or_drug_target": (1.5, """
        BCL2 MCL1 BCL2L1 BAX BCL2A1 MDM2 MDM4 CDKN2A CDKN1B CDKN2B RB1 CCND1 CCND3 CDK4 CDK9 AURKA AURKB PLK1 PIM1
        PIM2 SYK AXL MERTK PIK3CD AKT1 MTOR PTEN MAP2K1 MAPK1 RAF1 SOS1 GRB2 GAB2 LYN HCK FGR JAK1 SOCS1 CISH IL3
        CSF2 CSF3 KITLG FLT3LG CXCL12 VEGFA HIF1A DOT1L MEN1 BRD4 KDM1A HDAC1 HDAC2 HDAC3 PRMT5 DHODH XPO1 SMO GLI1
        CTNNB1 SIRPA TERT TOP2A SAMHD1 DCK SLC29A1 CDA RRM1 RRM2 ABCC1 NQO1 HSP90AA1 PARP1 WEE1 CHEK1 ATR BIRC5
        XIAP TNFSF10 FAS CASP3 CASP8 S100A8 S100A9 TRIB1 TRIB2 PRAME CCNA1 MSLN CALCRL IGFBP2 LGALS1 LGALS9 CD274
        PDCD1 CTLA4 TIGIT IDO1"""),
}


def main():
    OUT.mkdir(exist_ok=True)
    lib = get_library("hsapiens")
    table = pd.read_parquet(lib.path / "genes.parquet")
    coding = sorted(set(table.loc[table.feature_type.isin(PROTEIN_CODING_TYPES["hsapiens"]), "symbol"]))

    rows, seen = [], set()
    for category, (weight, genes) in POOL.items():
        for g in genes.split():
            if g in seen:
                raise SystemExit(f"{g} is listed twice in the pool")
            seen.add(g)
            rows.append({"gene": g, "category": category, "weight": weight})
    pool = pd.DataFrame(rows)
    bad = sorted(set(pool.gene) - set(coding))
    if bad:
        raise SystemExit(f"not approved protein-coding HGNC symbols: {bad}")
    pool.drop(columns="weight").to_csv(OUT / "aml_gene_pool.tsv", sep="\t", index=False)

    rng = np.random.default_rng(SEED)
    picked = pool.iloc[np.sort(rng.choice(len(pool), N_GENES, replace=False))].reset_index(drop=True)
    (OUT / "aml_200genes.txt").write_text("\n".join(picked.gene) + "\n")

    # simulated priority score: category weight plus noise, so the top of the list is rich in driver genes
    picked["score"] = (picked.weight + rng.normal(0, 1, N_GENES)).round(3)
    scored = picked.sort_values("score", ascending=False)
    scored[["gene", "score"]].to_csv(OUT / "aml_200genes_scored.csv", index=False)

    # simulated DE table: z ~ N(0, 1) for every protein-coding gene, + 2.5 for the 200 genes
    z = rng.normal(0, 1, len(coding))
    z[np.isin(coding, picked.gene)] += 2.5
    de = pd.DataFrame({"gene": coding, "log2FoldChange": (0.5 * z).round(4), "pvalue": 2 * stats.norm.sf(np.abs(z))})
    de["padj"] = stats.false_discovery_control(de.pvalue)
    de.sort_values("pvalue").to_csv(OUT / "aml_simulated_de_table.csv", index=False, float_format="%.4g")

    # simulated background of "detected" genes
    rest = np.array([g for g in coding if g not in set(picked.gene)])
    background = sorted(set(picked.gene) | set(rng.choice(rest, 12000 - N_GENES, replace=False)))
    (OUT / "aml_background.txt").write_text("\n".join(background) + "\n")

    print(f"pool {len(pool)} genes; categories of the {N_GENES} drawn:")
    print(picked.category.value_counts().to_string())
    print(f"protein-coding genes {len(coding)}; background {len(background)}")
    print("top of the scored list:", scored.gene.head(12).tolist())


if __name__ == "__main__":
    main()
