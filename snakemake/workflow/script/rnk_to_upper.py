#!/usr/bin/env python
"""
Standardize a GSEA preranked list.

Accepts .xlsx / .txt / .rnk files that are either:
  - the classic 2-column rank file (gene, ranking metric), or
  - a wider DEG / annotation table (for example GeneID, GeneName, log2FC, padj)

The script detects the gene and ranking columns, cleans gene symbols, and writes
a 2-column RNK file for GSEAPreranked.
"""
from __future__ import print_function

import re
import sys

import pandas as pd


print(
    "function: detect gene/rank columns, make gene symbols upper case, "
    "remove spaces/quotes, then save a 2-column txt file for GSEA"
)
print("usage: rnk_to_upper.py file.xlsx/file.txt/file.rnk")
print("path/file.xlsx or path/file.rnk will be converted to a sibling .txt RNK file")

if len(sys.argv) < 2:
    sys.exit("Error: missing input file\n")

fname = sys.argv[1]


GENE_SYMBOL_NAMES = [
    "gene_symbol",
    "genesymbol",
    "symbol",
    "hgnc_symbol",
    "mgi_symbol",
    "external_gene_name",
    "gene_name",
    "genename",
    "gene",
    "name",
]
GENE_ID_NAMES = [
    "gene_id",
    "geneid",
    "ensembl",
    "ensembl_id",
    "ensembl_gene_id",
    "id",
]
NON_GENE_NAMES = {
    "gene_type",
    "genetype",
    "description",
    "chromosome",
    "chr",
    "strand",
    "start",
    "end",
    "length",
    "biotype",
    "gene_biotype",
}
LFC_NAMES = [
    "log2foldchange_shrunken",
    "log2foldchange_shrinked",
    "log2foldchange",
    "log2_fold_change",
    "log2fc",
    "logfc",
    "log2_fc",
    "lfc",
    "foldchange",
    "fold_change",
]
STAT_NAMES = [
    "stat",
    "wald_stat",
    "waldstat",
    "wald",
    "t",
    "score",
    "rank",
    "ranking_metric",
    "metric",
]
PVALUE_NAME_RE = re.compile(
    r"(^|_)(p_?values?|p_?vals?|padj|p_adj|adj_p|fdr|q_?values?|q_?vals?)(_|$)"
)
ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G[0-9]+(\.[0-9]+)?$", re.IGNORECASE)


def normalize_colname(name):
    name = str(name).strip().lstrip("#").strip().lower()
    name = re.sub(r"[\s\.\-]+", "_", name)
    name = re.sub(r"_+", "_", name).strip("_")
    return name


def containslower(string):
    if string is None or (isinstance(string, float) and pd.isna(string)):
        return False
    string = str(string)
    return any(char.islower() for char in string)


def as_numeric(series):
    return pd.to_numeric(series, errors="coerce")


def numeric_fraction(series):
    values = as_numeric(series)
    if len(values) == 0:
        return 0.0
    return float(values.notna().mean())


def looks_like_ensembl(series):
    sample = series.dropna().astype(str).str.strip()
    sample = sample[sample != ""]
    if sample.empty:
        return False
    return float(sample.map(lambda x: bool(ENSEMBL_RE.match(x))).mean()) >= 0.5


def is_pvalue_name(norm_name):
    return bool(PVALUE_NAME_RE.search(norm_name))


def load_table(path):
    if path.endswith(".xlsx"):
        df = pd.read_excel(path)
        outname = re.sub(r"\.xlsx$", ".txt", path)
    elif path.endswith(".txt"):
        df = pd.read_table(path, header=0)
        outname = path
    elif path.endswith(".rnk"):
        df = pd.read_table(path, header=0)
        outname = path + ".txt"
    else:
        sys.exit("Error: File format not .xlsx, nor .txt, nor .rnk, Exit\n")
    if df.shape[1] < 2:
        sys.exit("Error: RNK/DEG table must contain at least 2 columns\n")
    df.columns = [str(c) for c in df.columns]
    return df, outname


def pick_named_column(norm_names, candidates, skip=None):
    skip = skip or set()
    for candidate in candidates:
        for idx, norm in enumerate(norm_names):
            if idx in skip:
                continue
            if norm == candidate:
                return idx
    return None


def pick_gene_column(df, norm_names):
    # Classic 2-column rank files, including MSHEET comparison-name headers.
    if df.shape[1] == 2 and numeric_fraction(df.iloc[:, 1]) >= 0.8:
        return 0, "two-column rank file"

    symbol_idx = pick_named_column(norm_names, GENE_SYMBOL_NAMES)
    if symbol_idx is not None and numeric_fraction(df.iloc[:, symbol_idx]) < 0.5:
        return symbol_idx, "gene symbol column name"

    id_idx = pick_named_column(norm_names, GENE_ID_NAMES)
    if id_idx is not None and numeric_fraction(df.iloc[:, id_idx]) < 0.5:
        # Prefer symbols when the ID column is Ensembl and another text column exists.
        if looks_like_ensembl(df.iloc[:, id_idx]):
            for idx, norm in enumerate(norm_names):
                if idx == id_idx or norm in NON_GENE_NAMES:
                    continue
                if numeric_fraction(df.iloc[:, idx]) < 0.5 and not looks_like_ensembl(df.iloc[:, idx]):
                    if norm in GENE_SYMBOL_NAMES or idx != 0:
                        return idx, "gene symbol column preferred over Ensembl ID"
        return id_idx, "gene ID column name"

    # Fallback: first mostly non-numeric column that is not annotation metadata.
    for idx, norm in enumerate(norm_names):
        if norm in NON_GENE_NAMES:
            continue
        if numeric_fraction(df.iloc[:, idx]) < 0.5:
            return idx, "first non-numeric column"

    sys.exit("Error: could not detect a gene ID/symbol column\n")


def rank_column_score(series, norm_name):
    values = as_numeric(series).dropna()
    if values.empty:
        return None
    n_pos = int((values > 0).sum())
    n_neg = int((values < 0).sum())
    signed = n_pos > 0 and n_neg > 0
    max_abs = float(values.abs().max())
    value_range = float(values.max() - values.min())
    in_unit_interval = bool(((values >= 0) & (values <= 1)).all())
    pvalue_like = is_pvalue_name(norm_name) or (in_unit_interval and not signed and max_abs <= 1)
    return {
        "signed": signed,
        "max_abs": max_abs,
        "range": value_range,
        "pvalue_like": pvalue_like,
        "in_unit_interval": in_unit_interval,
    }


def pick_rank_column(df, norm_names, gene_idx):
    if df.shape[1] == 2 and numeric_fraction(df.iloc[:, 1]) >= 0.8:
        return 1, "two-column rank file"

    skip = {gene_idx}
    lfc_idx = pick_named_column(norm_names, LFC_NAMES, skip=skip)
    if lfc_idx is not None and numeric_fraction(df.iloc[:, lfc_idx]) >= 0.8:
        return lfc_idx, "log2 fold-change column name"

    stat_idx = pick_named_column(norm_names, STAT_NAMES, skip=skip)
    if stat_idx is not None and numeric_fraction(df.iloc[:, stat_idx]) >= 0.8:
        return stat_idx, "ranking statistic column name"

    candidates = []
    for idx, norm in enumerate(norm_names):
        if idx == gene_idx:
            continue
        if numeric_fraction(df.iloc[:, idx]) < 0.8:
            continue
        score = rank_column_score(df.iloc[:, idx], norm)
        if score is None:
            continue
        candidates.append((idx, norm, score))

    if not candidates:
        sys.exit("Error: could not detect a numeric ranking column\n")

    non_p = [c for c in candidates if not c[2]["pvalue_like"]]
    pool = non_p if non_p else candidates

    def sort_key(item):
        idx, _norm, score = item
        return (
            1 if score["signed"] else 0,
            1 if score["max_abs"] > 1 else 0,
            score["range"],
            -idx,
        )

    pool = sorted(pool, key=sort_key, reverse=True)
    idx, _norm, score = pool[0]
    if score["pvalue_like"]:
        reason = "numeric p-value-like column (no signed ranking metric found)"
    elif score["signed"]:
        reason = "signed numeric column"
    else:
        reason = "numeric column with the largest ranking range"
    return idx, reason


def clean_gene_symbols(series):
    genes = series.astype(str).str.strip()
    genes = genes.replace({"nan": pd.NA, "None": pd.NA, "": pd.NA})
    genes = genes.str.replace(" ", "", regex=False)
    genes = genes.str.replace("\"", "", regex=False)
    genes = genes.str.replace("'", "", regex=False)
    genes = genes.str.upper()
    return genes


def standardize_rnk(df):
    norm_names = [normalize_colname(c) for c in df.columns]
    gene_idx, gene_reason = pick_gene_column(df, norm_names)
    rank_idx, rank_reason = pick_rank_column(df, norm_names, gene_idx)

    gene_col = df.columns[gene_idx]
    rank_col = df.columns[rank_idx]
    print("detected gene column: {} ({})".format(gene_col, gene_reason))
    print("detected rank column: {} ({})".format(rank_col, rank_reason))

    out = pd.DataFrame(
        {
            "# " + str(gene_col).lstrip("#").strip(): clean_gene_symbols(df.iloc[:, gene_idx]),
            str(rank_col).lstrip("#").strip(): as_numeric(df.iloc[:, rank_idx]),
        }
    )

    n_before = len(out)
    out = out.dropna()
    n_dropped_na = n_before - len(out)
    if n_dropped_na:
        print("dropped {} rows with missing gene or rank values".format(n_dropped_na))

    gene_name = out.columns[0]
    rank_name = out.columns[1]
    n_dup = int(out[gene_name].duplicated().sum())
    if n_dup:
        out = out.assign(_abs=out[rank_name].abs())
        out = out.sort_values("_abs", ascending=False).drop_duplicates(gene_name, keep="first")
        out = out.drop(columns=["_abs"])
        print("collapsed {} duplicate gene symbols, keeping largest absolute rank".format(n_dup))

    if out.empty:
        sys.exit("Error: no usable gene/rank rows remained after cleaning\n")

    ranks = out[rank_name]
    if (ranks > 0).all() or (ranks < 0).all():
        print(
            "WARNING: ranking metric has values of only one sign. "
            "GSEA preranked works best with a full ranked list that includes both up- and down-regulated genes."
        )
    if looks_like_ensembl(out[gene_name]):
        print(
            "WARNING: gene column looks like Ensembl IDs. "
            "MSigDB symbol GMTs will not match unless the gene sets also use Ensembl IDs."
        )
    if is_pvalue_name(normalize_colname(rank_col)):
        print(
            "WARNING: ranking by a p-value-like column loses direction. "
            "Prefer log2 fold change or another signed statistic when available."
        )

    out = out.sort_values(rank_name, ascending=False)
    print("kept {} genes for GSEA".format(len(out)))
    return out


df, outname = load_table(fname)
print("input:\n", fname, "\n", df.head())

rnk = standardize_rnk(df)
rnk.to_csv(outname, index=False, header=True, sep="\t")
print("saved standardized RNK to ", outname)
print("output:\n", outname, "\n", rnk.head())
