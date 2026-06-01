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

meta = abc_cache.get_metadata_dataframe(
    directory="WMB-10X", file_name="cell_metadata_with_cluster_annotation"
)
# cell.set_index("cell_label", inplace=True)
dien_regions = ["HY", "LSX", "MB", "P", "PAL", "sAMY", "STRd", "STRv", "TH"]
cells_diencephalon = meta[meta["region_of_interest_acronym"].isin(dien_regions)]

print(f"All cells count: {len(meta)}")
print(f"Diencephalon cells count: {len(cells_diencephalon)}")


columns_of_interest = ["cell_label", "brain_section_label", "region_of_interest_acronym", "dataset_label", "cluster_alias", "neurotransmitter", "class", "subclass", "supertype", "cluster"]

metadata_subset = cells_diencephalon[columns_of_interest]

metadata_subset.to_csv("../../data/diencephalon/metadata.csv", index = False)
