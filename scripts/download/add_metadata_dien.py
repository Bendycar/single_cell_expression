#!/usr/bin/env python

import pandas as pd
import numpy as np
from typing import List
from pathlib import Path
import anndata
import time
import matplotlib.pyplot as plt

from abc_atlas_access.abc_atlas_cache.abc_project_cache import AbcProjectCache

download_base = Path("../../data/abc_atlas")
abc_cache = AbcProjectCache.from_cache_dir(download_base)

cell = abc_cache.get_metadata_dataframe(
    directory="WMB-10X", file_name="cell_metadata_with_cluster_annotation"
)
# cell.set_index("cell_label", inplace=True)

diencephalon_cells = pd.read_csv("../../data/diencephalon/diencephalon_cells_raw.csv")

cells_with_metadata = pd.merge(diencephalon_cells, cell)

print(f"All cells count: {len(cell)}")
print(f"Diencephalon cells count: {len(diencephalon_cells)}")
print(f"Merged cells count: {len(cells_with_metadata)}")

print(cells_with_metadata.columns)

columns_of_interest = ["cell_label", "brain_section_label", "region_of_interest_acronym", "dataset_label", "cluster_alias", "neurotransmitter", "class", "subclass", "supertype", "cluster"]

metadata_subset = cells_with_metadata[columns_of_interest]

metadata_subset.to_csv("../../data/diencephalon/metadata.csv", index = False)
