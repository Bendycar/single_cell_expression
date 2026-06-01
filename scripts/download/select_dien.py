#!/usr/bin/env python
# Repurposing code from tutorial 2 to filter the ENTIRE mouse brain to only expression matrices where region of interest == diencephalon
# This produces a huge CSV that I use for the violin plots pipeline

import pandas as pd
import numpy as np
from typing import List
from pathlib import Path
import anndata
import time
import matplotlib.pyplot as plt

from abc_atlas_access.abc_atlas_cache.abc_project_cache import AbcProjectCache
from abc_atlas_access.abc_atlas_cache.anndata_utils import get_gene_data


download_base = Path(f"../../data/abc_atlas")
abc_cache = AbcProjectCache.from_cache_dir(download_base)

cell = abc_cache.get_metadata_dataframe(directory="WMB-10X", file_name="cell_metadata")
cell.set_index("cell_label", inplace=True)

matrices = cell.groupby(["dataset_label", "feature_matrix_label"])[
    ["library_label"]
].count()
matrices.columns = ["cell_count"]

gene = abc_cache.get_metadata_dataframe(directory="WMB-10X", file_name="gene")
# gene.set_index("gene_symbol")


print(f"Manifest:\n {abc_cache.current_manifest}")
print(f"Cells:\n {cell.head()}")
print(f"Number of Cells:\n {len(cell)}")
print(f"Genes:\n {gene.head()}")
print(f"Number of Genes:\n {len(gene)}")
print(f"Matrices:\n {matrices}")
print(f"Matrix indices:\n {matrices.index}")
print(f"Cell columns: {cell.columns}")

dien_regions = ["HY", "LSX", "MB", "P", "PAL", "sAMY", "STRd", "STRv", "TH"]
cells_diencephalon = cell[cell["region_of_interest_acronym"].isin(dien_regions)]
gene_names = list(gene["gene_symbol"]) # Selecting ALL genes

# Below lines taken from: https://alleninstitute.github.io/abc_atlas_access/notebooks/general_accessing_10x_snRNASeq_tutorial.html
print("Before get_gene_data", flush = True)
cb_gene_data = get_gene_data(
    abc_atlas_cache=abc_cache,
    all_cells=cells_diencephalon,
    all_genes=gene,
    selected_genes=gene_names,
    data_type = "raw", # We have decided we want raw counts for this analysis
    chunk_size = 1024
)
print("After get_gene_data", flush = True)
cb_gene_data = cb_gene_data[pd.notna(cb_gene_data[cb_gene_data.columns[0]])]
cb_gene_data = cb_gene_data.groupby(cb_gene_data.columns, axis=1).sum() #Allen database has multiple ensembl IDs mapping to single gene name -- this collapses them

print(len(cb_gene_data))
print(len(cells_diencephalon))

#cells_diencephalon.to_csv("../../data/diencephalon/diencephalon_cells_raw.csv")
#cb_gene_data.to_csv("../../data/diencephalon/diencephalon_expression_matrix_raw.csv")
#gene.to_csv("../../data/diencephalon/genes.csv", index = False)
