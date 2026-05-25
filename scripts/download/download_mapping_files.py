#!/usr/bin/env python
# This script downloads the precomputed stats files needed to run mapmycells
import abc_atlas_access.abc_atlas_cache.abc_project_cache as cache_module

import os
import pathlib

cache_dir = "../../data/abc_atlas"

if not pathlib.Path(cache_dir).is_dir():
    raise RuntimeError(
        f"\n{cache_dir}\nis not a valid directory on your system\n"
        "set cache_dir above to a directory where you wish to download "
        "and store data from abc_atlas_access."
    )

abc_cache = cache_module.AbcProjectCache.from_cache_dir(cache_dir)
print(abc_cache.list_directories)
print(abc_cache.list_mapmycells_files(directory="WMB-taxonomy"))

wmb_marker_path = abc_cache.get_file_path(
    directory="WMB-taxonomy",
    file_name="mouse_markers_230821"
)

wmb_precomputed_path = abc_cache.get_file_path(
    directory="WMB-taxonomy",
    file_name="precomputed_stats_ABC_revision_230821"
)

