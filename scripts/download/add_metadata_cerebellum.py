#!/usr/bin/env python

import pandas as pd
import numpy as np
from typing import List
from pathlib import Path
import anndata
import time
import matplotlib.pyplot as plt

from abc_atlas_access.abc_atlas_cache.abc_project_cache import AbcProjectCache

download_base = Path(f"../../data/abc_atlas")
abc_cache = AbcProjectCache.from_cache_dir(download_base)

cell = abc_cache.get_metadata_dataframe(
    directory="WMB-10X", file_name="cell_metadata_with_cluster_annotation"
)
# cell.set_index("cell_label", inplace=True)
roi = abc_cache.get_metadata_dataframe(directory='WMB-10X', file_name='region_of_interest_metadata')
roi.set_index('acronym', inplace=True)
roi.rename(columns={'order': 'region_of_interest_order',
                    'color_hex_triplet': 'region_of_interest_color'},
           inplace=True)
roi.head(5)

counts = abc_cache.get_metadata_dataframe(directory='WMB-10X', file_name='cluster_annotation_term_with_counts')
counts.head(5)

#cerebellum_cells = pd.read_csv(f"../../data/cerebellum/cerebellum_cells_raw.csv")
#
#cells_with_metadata = pd.merge(cerebellum_cells, cell)
#
#print(f"All cells count: {len(cell)}")
#print(f"Cerebellum cells count: {len(cerebellum_cells)}")
#print(f"Merged cells count: {len(cells_with_metadata)}")
#
#print(cells_with_metadata.columns)
#
#columns_of_interest = ["cell_label", "brain_section_label", "region_of_interest_acronym", "dataset_label", "cluster_alias", "neurotransmitter", "class", "subclass", "supertype", "cluster"]
#
#metadata_subset = cells_with_metadata[columns_of_interest]
#
#metadata_subset.to_csv("../../data/cerebellum/metadata.csv", index = False)
