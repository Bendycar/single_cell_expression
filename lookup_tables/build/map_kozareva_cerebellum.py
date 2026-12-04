#!/usr/bin/env python

import anndata
import copy
import json
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd
import pathlib
import tempfile

from abc_atlas_access.abc_atlas_cache.abc_project_cache import AbcProjectCache
from cell_type_mapper.cli.from_specified_markers import (
    FromSpecifiedMarkersRunner
)

os.environ['NUMEXPR_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

kozareva_h5ad_path = '/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/kozareva/raw_kozareva.h5ad'

abc_data_dir = pathlib.Path('../../data/abc_atlas')
scratch_dir = pathlib.Path('../../data/abc_atlas/scratch/kozareva_mapping')
precompute_dir = scratch_dir / 'precompute'
reference_dir = scratch_dir / 'reference'
query_dir = scratch_dir / 'query'

for dir_name in (scratch_dir, precompute_dir, reference_dir, query_dir):
    if not dir_name.exists():
        dir_name.mkdir(parents = True)

print(f'abc_data_dir: {abc_data_dir.absolute()}')
print(f'scratch_dir: {scratch_dir.absolute()}')

abc_cache = AbcProjectCache.from_cache_dir(abc_data_dir)
abc_cache.load_latest_manifest()

abc_cache.list_metadata_files(directory='WMB-10X')

abc_cache.get_directory_metadata(directory='WMB-taxonomy')
abc_cache.get_metadata_path(directory='WMB-10X', file_name='cell_metadata')

cell_metadata = abc_cache.get_metadata_dataframe(
    directory='WMB-10X',
    file_name='cell_metadata'
)

mapping_files_path = f"{abc_data_dir}/mapmycells/WMB-taxonomy/20240831" # Need to fix this to be version agnostic

baseline_marker_path = f"{mapping_files_path}/mouse_markers_230821.json" # Need to fix this to be version agnostic
baseline_precompute_path = f"{mapping_files_path}/precomputed_stats_ABC_revision_230821.h5" # Need to fix this to be version agnostic

baseline_json_output_path = f"{scratch_dir}/kozareva_cerebellum.json"
baseline_csv_output_path = f"{scratch_dir}/kozareva_cerebellum.csv"

gene_mapper_db_path = abc_cache.get_data_path(
    directory='mmc-gene-mapper',
    file_name='mmc_gene_mapper.2025-08-04' # Need to fix this to be version agnostic
)


cerebellum_cells = cell_metadata[cell_metadata.feature_matrix_label.str.contains('CB')]
print(len(cerebellum_cells))

#thalamus_cells = cell_metadata[cell_metadata.feature_matrix_label.str.contains('TH')]
#print(len(thalamus_cells))

#hypothalamus_cells = cell_metadata[cell_metadata.feature_matrix_label.str.contains('HY')]
#print(len(hypothalamus_cells))


taxonomy_df = abc_cache.get_metadata_dataframe(
    directory='WMB-taxonomy',
    file_name='cluster_to_cluster_annotation_membership')

# create a dict mapping cluster_alias to taxons in the cell
# type taxonomy
alias_to_truth = dict()
for cell in taxonomy_df.to_dict(orient='records'):
    alias = cell['cluster_alias']
    level = cell['cluster_annotation_term_set_label']
    node = cell['cluster_annotation_term_label']
    if alias not in alias_to_truth:
        alias_to_truth[alias] = dict()
    alias_to_truth[alias][level] = node
print(alias_to_truth)
valid_classes = set(
    [
        alias_to_truth[cl]['CCN20230722_CLAS']
        for cl in cerebellum_cells.cluster_alias.values # only change from allen tutorial -- was originally training_set.cluster_alias.values
    ]
)

#valid_classes.update(set(
#    [
#        alias_to_truth[cl]['CCN20230722_CLAS']
#        for cl in thalamus_cells.cluster_alias.values # Adding thalamus cells
#    ]
#))

#valid_classes.update(set(
#    [
#        alias_to_truth[cl]['CCN20230722_CLAS']
#        for cl in hypothalamus_cells.cluster_alias.values # Adding hypothalamus cells
#    ]
#))


classes_to_drop = list(
    set(
        [alias_to_truth[cl]['CCN20230722_CLAS']
         for cl in alias_to_truth
         if alias_to_truth[cl]['CCN20230722_CLAS'] not in valid_classes]
    )
)

nodes_to_drop = [('class', cl) for cl in classes_to_drop]

print('=======example nodes being dropped=======')
for pair in nodes_to_drop[:4]:
    print(pair)

baseline_mapping_config = {
    'query_path': str(kozareva_h5ad_path),
    'extended_result_path': str(baseline_json_output_path),
    'csv_result_path': str(baseline_csv_output_path),
    'tmp_dir': str(scratch_dir),
    'max_gb': 10,
    'cloud_safe': False,
    'verbose_stdout': False,
    'type_assignment': {
        'normalization': 'raw',
        'n_processors': 4,
        'chunk_size': 10000,
        'bootstrap_iteration': 100,
        'bootstrap_factor': 0.5,
        'rng_seed': 233211
    },
    'precomputed_stats': {
        'path': str(baseline_precompute_path)
    },
    'query_markers': {
        'serialized_lookup': str(baseline_marker_path)
    },
    "gene_mapping": {
        "db_path": str(gene_mapper_db_path)
    },
    'nodes_to_drop': nodes_to_drop,
    'drop_level': 'CCN20230722_SUPT'
}

mapping_runner = FromSpecifiedMarkersRunner(
    args=[],
    input_data=baseline_mapping_config
)

if __name__ == "__main__":
    mapping_runner.run()
