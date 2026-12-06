"""
Parse user input into QueryInput objects (design §3.1).

Recognised shapes (auto-detected):
  * one column of genes, or one line of genes   -> gene list (ORA)
  * several columns with a header row           -> one gene list per column (e.g. modules)
  * gene + numeric column                       -> ranked list (gene, score)
  * DE table (gene, log2FoldChange, pvalue...)  -> one ranked list; the score is, in this order,
        1. a test-statistic column (stat, t, ...)
        2. sign(fold change) x -log10(raw P)
        3. sign(fold change) x -log10(adjusted P), when no raw P column exists (noted in the run)
        4. the fold change alone, when no P column exists (noted in the run)
        5. -log10(P) without a sign, when no fold-change column exists (noted in the run)
    A table with more than one numeric column and none of these columns is rejected (InputError)
    rather than ranked by an arbitrary column. The gene column is found by its header
    (gene, symbol, ...), else it is the first non-numeric column.
"""
from __future__ import annotations

import csv
import io
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .schema import QueryInput

HEADER_WORDS = {"gene", "genes", "symbol", "gene_symbol", "genesymbol", "gene_name", "id",
                "gene_id", "name", "feature", "features"}
FC_COLS = ["log2foldchange", "log2fc", "logfc", "avg_log2fc", "avg_logfc"]
P_COLS = ["pvalue", "p_val", "pval", "p.value", "p"]
PADJ_COLS = ["padj", "p_val_adj", "adj.p.val", "fdr", "qvalue", "p_adj", "p.adjust", "qval", "q_value"]
STAT_COLS = ["stat", "wald", "t", "maxwaldstat", "score", "statistic"]


class InputError(ValueError):
    """The input was read but cannot be turned into a gene list or ranking; the message says why."""


def _clean(tokens) -> list[str]:
    out, seen = [], set()
    for t in tokens:
        t = str(t).strip().strip('"').strip("'").strip()
        if not t or t.lower() in ("nan", "na", "none"):
            continue
        if t not in seen:
            seen.add(t)
            out.append(t)
    return out


def _normalise(text: str) -> str:
    return text.replace("\r\n", "\n").replace("\r", "\n").strip("\n")


def _row_names_header(text: str, sep: str) -> bool:
    """True when the header row is one field shorter than every data row: the layout written by R's
    write.table(), where the row names (the genes) have no column name."""
    rows = [r for r in csv.reader(io.StringIO("\n".join(text.split("\n", 21)[:21])), delimiter=sep) if r]
    return len(rows) >= 2 and all(len(r) == len(rows[0]) + 1 for r in rows[1:])


def _read_table(text: str) -> pd.DataFrame:
    text = _normalise(text)
    first = text.split("\n", 1)[0]
    sep = "\t" if "\t" in first else ("," if "," in first else None)
    if sep is None and "\n" in text:
        # one score column written by R: the header is a single name, the rows are gene + value
        second = text.split("\n", 2)[1]
        alt = "\t" if "\t" in second else ("," if "," in second else None)
        if alt and _row_names_header(text, alt):
            sep = alt
    if sep is None:
        # whitespace / single column
        return pd.DataFrame({0: re.split(r"[\s;]+", text.strip())})
    if _row_names_header(text, sep):
        text = "gene" + sep + text
    try:
        return pd.read_csv(io.StringIO(text), sep=sep, header=None, dtype=str, keep_default_na=False)
    except pd.errors.ParserError as exc:        # e.g. a line with more fields than the first one
        raise InputError(f"the input cannot be read as a {'tab' if sep == chr(9) else 'comma'}-separated table: "
                         f"{str(exc).replace('Error tokenizing data. C error: ', '')}") from exc


def _is_numeric(col: pd.Series, frac: float = 0.9) -> bool:
    vals = pd.to_numeric(col.replace("", np.nan), errors="coerce")
    nonempty = (col.astype(str).str.strip() != "").sum()
    return nonempty > 0 and vals.notna().sum() >= frac * nonempty


def _is_number(token: str) -> bool:
    try:
        float(token)
        return True
    except ValueError:
        return False


def _find(lower: list[str], names: list[str], skip: int) -> int | None:
    return next((lower.index(c) for c in names if c in lower and lower.index(c) != skip), None)


def _ranked(df: pd.DataFrame, numeric_cols: list[int], name: str) -> list[QueryInput]:
    """Gene + score table or DE table -> one ranked list."""
    header = [str(x).strip() for x in df.iloc[0].tolist()]
    header_like = any(not _is_numeric(df.iloc[:1, i]) for i in numeric_cols)
    if header_like:
        body, lower = df.iloc[1:].reset_index(drop=True), [h.lower() for h in header]
    else:  # no header row
        body, lower = df, [f"c{i}" for i in range(df.shape[1])]

    # gene column: by header, else the first non-numeric column, else the first column
    gene_i = next((i for i, h in enumerate(lower) if h in HEADER_WORDS), None)
    if gene_i is None:
        gene_i = next((i for i in range(df.shape[1]) if i not in numeric_cols), 0)
    numeric_cols = [i for i in numeric_cols if i != gene_i]
    genes = body.iloc[:, gene_i].astype(str).str.strip()

    def num(i):
        return pd.to_numeric(body.iloc[:, i], errors="coerce")

    def shown(i):
        return header[i] if header_like else f"column {i + 1}"

    fc_i, p_i = _find(lower, FC_COLS, gene_i), _find(lower, P_COLS, gene_i)
    q_i, st_i = _find(lower, PADJ_COLS, gene_i), _find(lower, STAT_COLS, gene_i)
    notes = []
    if st_i is not None:
        score, source = num(st_i), f"statistic column '{shown(st_i)}'"
    elif fc_i is not None and p_i is not None:
        score = np.sign(num(fc_i)) * -np.log10(num(p_i).clip(lower=1e-300))
        source = f"sign('{shown(fc_i)}') x -log10('{shown(p_i)}')"
    elif fc_i is not None and q_i is not None:
        score = np.sign(num(fc_i)) * -np.log10(num(q_i).clip(lower=1e-300))
        source = f"sign('{shown(fc_i)}') x -log10('{shown(q_i)}')"
        notes.append(f"no raw P column found: genes are ranked by the adjusted P column '{shown(q_i)}' "
                     f"(signed by '{shown(fc_i)}'); adjusted P values have many ties")
    elif fc_i is not None:
        score, source = num(fc_i), f"fold-change column '{shown(fc_i)}'"
        notes.append(f"no P or statistic column found: genes are ranked by '{shown(fc_i)}' alone")
    elif p_i is not None or q_i is not None:
        i = p_i if p_i is not None else q_i
        score, source = -np.log10(num(i).clip(lower=1e-300)), f"-log10('{shown(i)}'), unsigned"
        notes.append(f"no fold-change or statistic column found: genes are ranked by -log10('{shown(i)}') "
                     f"without a direction (most significant first)")
    elif len(numeric_cols) == 1:
        score, source = num(numeric_cols[0]), f"score column '{shown(numeric_cols[0])}'"
    else:
        found = ", ".join(header) if header_like else "no header row"
        raise InputError(
            f"cannot choose a ranking column in '{name}': {len(numeric_cols)} numeric columns and none is a "
            f"recognised statistic ({', '.join(STAT_COLS)}), fold-change ({', '.join(FC_COLS)}) or P column "
            f"({', '.join(P_COLS + PADJ_COLS)}). Columns found: {found}. Rename the column to rank by, or "
            f"supply two columns (gene, score).")
    s = pd.Series(np.asarray(score, dtype=float), index=genes.values).dropna()
    if s.index.duplicated().any():
        # a gene listed more than once keeps its most extreme score (first row on ties)
        s = s.iloc[np.argsort(-s.abs().to_numpy(), kind="stable")]
        s = s[~s.index.duplicated(keep="first")]
    s = s[[g != "" and g.lower() not in ("nan", "na", "none") for g in s.index]]
    if s.empty:
        return []
    ordered = s.sort_values(ascending=False)
    return [QueryInput(name=name, genes=list(ordered.index), scores=ordered.to_dict(),
                       raw_genes=list(ordered.index), score_source=source, notes=notes)]


def parse_text(text: str, name: str = "query") -> list[QueryInput]:
    """Return the gene lists found in `text`; an empty list when no gene survives cleaning."""
    norm = _normalise(text)
    if not norm.strip():
        return []
    if "\n" not in norm.strip():
        # one line: gene separators may be commas, tabs, semicolons or spaces, unless a field is numeric
        tokens = [t for t in re.split(r"[\s,;]+", norm.strip()) if t]
        # a line of whole numbers is a list of numeric gene IDs (Entrez), not a gene with scores
        all_ids = len(tokens) > 1 and all(t.strip("\"'").isdigit() for t in tokens)
        if all_ids or not any(_is_number(t) for t in tokens):
            genes = _clean(tokens)
            if len(genes) > 1 and genes[0].lower() in HEADER_WORDS:
                genes = genes[1:]
            if len(genes) == 1 and genes[0].lower() in HEADER_WORDS:
                return []
            return [QueryInput(name=name, genes=genes, raw_genes=list(genes))] if genes else []
    df = _read_table(text)
    if df.shape[1] == 1:
        genes = _clean(df.iloc[:, 0])
        if genes and genes[0].lower() in HEADER_WORDS:
            genes = genes[1:]
        return [QueryInput(name=name, genes=genes, raw_genes=list(genes))] if genes else []

    header = [str(x).strip() for x in df.iloc[0].tolist()]
    body = df.iloc[1:].reset_index(drop=True)

    # DE table / ranked list: a numeric column is present
    numeric_cols = [i for i in range(df.shape[1]) if _is_numeric(body.iloc[:, i])]
    if numeric_cols == [0] and not any(h.lower() in HEADER_WORDS for h in header[1:]):
        numeric_cols = []       # a numeric first column beside gene columns: lists of numeric IDs, not scores
    if numeric_cols:
        return _ranked(df, numeric_cols, name)

    # several gene columns -> one list per column
    out = []
    has_header = any(h.lower() in HEADER_WORDS or re.search(r"module|cluster|list|set|up|down", h, re.I)
                     for h in header)
    if not has_header and len(body):
        # names built on a shared stem (TEX_G1, TEX_G2, ...) that the first data row does not share
        stem = os.path.commonprefix([h for h in header if h])
        row1 = [str(x).strip() for x in body.iloc[0].tolist()]
        has_header = len(stem) >= 3 and not any(x.startswith(stem) for x in row1 if x)
    cols = body if has_header else df
    for i in range(df.shape[1]):
        nm = header[i] if has_header and header[i] else f"{name}_{i + 1}"
        genes = _clean(cols.iloc[:, i])
        if genes:
            out.append(QueryInput(name=nm, genes=genes, raw_genes=list(genes)))
    return out


EXCEL_SUFFIXES = (".xlsx", ".xls")


def _excel_text(source) -> str:
    """First sheet of an Excel workbook (a path or a binary file object) as tab-separated text."""
    try:
        df = pd.read_excel(source, header=None, dtype=str)
    except Exception as exc:        # not a workbook, or the engine for this format is not installed
        raise InputError(f"the Excel file cannot be read: {type(exc).__name__}: {exc}") from exc
    return df.dropna(how="all").dropna(axis=1, how="all").to_csv(sep="\t", index=False, header=False)


def parse_bytes(data: bytes, filename: str) -> list[QueryInput]:
    """Parse the content of an uploaded file; the file name decides between Excel and text."""
    path = Path(filename or "upload")
    if path.suffix.lower() in EXCEL_SUFFIXES:
        text = _excel_text(io.BytesIO(data))
    else:
        text = data.decode("utf-8-sig", errors="replace")
    return parse_text(text, name=re.sub(r"[^\w.-]+", "_", path.stem) or "upload")


def parse_file(path: str | Path) -> list[QueryInput]:
    return parse_bytes(Path(path).read_bytes(), Path(path).name)
