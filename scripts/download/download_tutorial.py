#!/usr/bin/env python
# Tutorial from https://alleninstitute.github.io/abc_atlas_access/notebooks/getting_started.html#
# To use, you must create an environment with the pip command provided in their notebook
# This gives you access to the API to download data

from pathlib import Path
from abc_atlas_access.abc_atlas_cache.abc_project_cache import AbcProjectCache

download_base = Path(f"../../data/abc_atlas")
abc_cache = AbcProjectCache.from_cache_dir(download_base)

mouse_metadata_list = abc_cache.get_directory_metadata("WMB-taxonomy")

abc_cache.get_directory_expression_matrices("WMB-10Xv2")
abc_cache.get_directory_expression_matrices("WMB-10Xv3")
abc_cache.get_directory_expression_matrices("WMB-10XMulti")

cell = abc_cache.get_metadata_dataframe(
    directory="WMB-10X", file_name="cell_metadata"
).set_index("cell_label")

gene = abc_cache.get_metadata_dataframe(
    directory="WMB-10X", file_name="gene"
).set_index("gene_identifier")
