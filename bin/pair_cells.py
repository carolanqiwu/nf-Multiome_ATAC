#!/usr/bin/env python
"""Pair filtered RNA and ATAC cells of one sample by barcode.

Each cell is labelled paired, RNA-only or ATAC-only. The "-only" labels mean the
other modality did not pass its own filters, not that it was not measured.
Writes raw-count h5ads for both modalities; cell names are <sample>#<barcode>.
"""
import argparse
import os

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("name", help="Sample name.")
parser.add_argument("rna_h5ad", help="Filtered RNA h5ad with raw counts in layers['counts'].")
parser.add_argument("atac_dir", help="ArchR project with peak_counts/ and cell_qc.csv.")
args = parser.parse_args()


def raw_counts(matrix):
    matrix = csr_matrix(matrix)
    if not np.array_equal(matrix.data, np.round(matrix.data)):
        raise ValueError("expected integer counts")
    return matrix.astype(np.float32)


# RNA
src = ad.read_h5ad(args.rna_h5ad)
rna = ad.AnnData(raw_counts(src.layers["counts"]), obs=src.obs.copy(), var=src.var.copy())
prefix = f"{args.name}#"
rna.obs_names = [c if c.startswith(prefix) else prefix + c for c in rna.obs_names]

# ATAC
peak_dir = os.path.join(args.atac_dir, "peak_counts")
cells = pd.read_csv(os.path.join(peak_dir, "cells.csv")).iloc[:, 0].astype(str)
peaks = pd.read_csv(os.path.join(peak_dir, "peaks.csv"))
peaks.index = (
    peaks["seqnames"] + ":" + peaks["start"].astype(str) + "-" + peaks["end"].astype(str)
)
qc = pd.read_csv(os.path.join(args.atac_dir, "cell_qc.csv"), index_col="cell")
counts = mmread(os.path.join(peak_dir, "counts.mtx")).T
atac = ad.AnnData(
    raw_counts(counts), obs=qc.loc[cells].drop(columns=["Sample", "pass_nucleosome", "pass_doublet", "pass_atac"]), var=peaks
)

for a in (rna, atac):
    assert a.obs_names.is_unique and a.var_names.is_unique

# Pair by barcode
barcodes = rna.obs_names.union(atac.obs_names)
in_rna, in_atac = barcodes.isin(rna.obs_names), barcodes.isin(atac.obs_names)
pairing = pd.DataFrame(
    {
        "sample": args.name,
        "barcode": barcodes.str.slice(len(prefix)),
        "pairing": np.select([in_rna & in_atac, in_rna], ["paired", "RNA-only"], "ATAC-only"),
    },
    index=pd.Index(barcodes, name="cell"),
)
for a in (rna, atac):
    a.obs["sample"] = args.name
    a.obs["pairing"] = pd.Categorical(pairing.loc[a.obs_names, "pairing"])

rna_cols = ["n_genes_by_counts", "total_counts", "pct_counts_mito", "doublet_score", "leiden"]
atac_cols = ["TSSEnrichment", "nFrags", "nucleosome_signal", "BlacklistRatio", "DoubletEnrichment"]
pairing = pairing.join(rna.obs[[c for c in rna_cols if c in rna.obs]].add_prefix("rna_"))
# ATAC QC is also given for RNA-only cells that passed the TSS and fragment cutoffs
pairing = pairing.join(qc[[c for c in atac_cols + ["cellranger_cell"] if c in qc]].add_prefix("atac_"))

n = pairing["pairing"].value_counts()
summary = pd.DataFrame(
    [
        {
            "sample": args.name,
            "rna_cells": rna.n_obs,
            "atac_cells": atac.n_obs,
            "paired": n.get("paired", 0),
            "RNA-only": n.get("RNA-only", 0),
            "ATAC-only": n.get("ATAC-only", 0),
        }
    ]
)
pairing.to_csv(f"{args.name}_cell_pairing.csv")
summary.to_csv(f"{args.name}_pairing_summary.csv", index=False)
rna.write_h5ad(f"{args.name}_rna.h5ad", compression="gzip")
atac.write_h5ad(f"{args.name}_atac.h5ad", compression="gzip")
print(summary.to_string(index=False))
