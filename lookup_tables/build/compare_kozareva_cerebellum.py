#!/usr/bin/env python
"""Compare Allen mapping results to the original Kozareva cell-type labels."""

import pandas as pd
import pathlib

mapping_csv = pathlib.Path('../../data/abc_atlas/scratch/kozareva_mapping/kozareva_cerebellum.csv')
meta_path = pathlib.Path('/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/kozareva/metadata.tsv')

# mapmycells writes a few header comment lines before the table
mapping = pd.read_csv(mapping_csv, comment='#', low_memory=False)
mapping = mapping.set_index('cell_id')
print(f'mapped cells: {len(mapping)}')

meta = pd.read_csv(meta_path, sep='\t', index_col=0, low_memory=False)
print(f'metadata rows: {len(meta)}')

# Kozareva "cell_type" is the coarse label; "cluster"/"subcluster" are finer
label_col = 'cluster' if 'cluster' in meta.columns else 'cell_type'
joined = mapping.join(meta[[label_col]], how='left')

print('\n=== Kozareva original abundances ===')
koz_counts = joined[label_col].value_counts(dropna=False)
print(koz_counts.to_string())

print('\n=== Allen subclass abundances ===')
allen_counts = joined['subclass_name'].value_counts()
print(allen_counts.head(25).to_string())

print('\n=== Cross-tab: Kozareva cell_type x Allen subclass_name ===')
ct = pd.crosstab(joined[label_col], joined['subclass_name'])
# keep only subclasses that are the top assignment for some Kozareva label
top_allen = set()
for koz_label, row in ct.iterrows():
    top_allen.update(row.nlargest(3).index)
ct_trim = ct[sorted(top_allen)]
print(ct_trim.to_string())

out = pathlib.Path('kozareva_vs_allen_crosstab.csv')
ct.to_csv(out)
print(f'\nFull crosstab written to {out}')

# Per-Kozareva-label dominant Allen assignment + purity
print('\n=== Dominant Allen subclass per Kozareva label ===')
rows = []
for koz_label, row in ct.iterrows():
    total = row.sum()
    top = row.idxmax()
    purity = row.max() / total if total else 0
    rows.append((koz_label, int(total), top, int(row.max()), f'{purity:.1%}'))
summary = pd.DataFrame(rows, columns=['kozareva_label', 'n_cells',
                                      'top_allen_subclass', 'n_top', 'purity'])
summary = summary.sort_values('n_cells', ascending=False)
print(summary.to_string(index=False))
#summary.to_csv('kozareva_vs_allen_summary_cerebellum.csv', index=False)
