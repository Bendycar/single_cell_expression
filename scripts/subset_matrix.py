#!/usr/bin/env python
import scipy.io as sio
import pandas as pd
import argparse


def get_args():
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-d",
        "--data_dir",
        help="Directory containing files matrix.mtx, genes.tsv, and barcodes.csv -- standard 10X sequencing output",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-g",
        "--genes_of_interest",
        help="Csv file containing genes of interest in the first column",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-o",
        "--output_dir",
        help="Where you would like your output files to go",
        type=str,
        required=True,
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()
    data_dir = args.data_dir
    genes_of_interest = args.genes_of_interest
    output_dir = args.output_dir

    matrix = sio.mmread(f"{data_dir}/matrix.mtx").tocsr()  # compressed sparse row
    genes = pd.read_csv(f"{data_dir}/genes.tsv", header=None)[
        0
    ].tolist()  # Captures list of genes in the first column -- this will not work if the file is organized differently!
    genes_of_interest = pd.read_csv(genes_of_interest)
    genes_of_interest = genes_of_interest.iloc[
        :, 0
    ].tolist()  # Same as above, but this assumes there IS a header line

    ### Finding indices of genes of interest in genes file, then selecting these from the matrix file ###
    ### We can assume these indices match because that's how 10X files are arranged  ###
    gene_indices = []
    found_genes = []
    not_found = []

    gene_set = {
        g.lower(): i for i, g in enumerate(genes)
    }  # All genes are made lowercase to ensure case insensitive search
    for gene_interest in genes_of_interest:
        gene_lower = gene_interest.lower()
        if gene_lower in gene_set:
            gene_indices.append(gene_set[gene_lower])
            found_genes.append(gene_interest)
        else:
            not_found.append(gene_interest)

    matrix_subset = matrix[gene_indices, :]

    if not_found:
        print(
            f"WARNING: {len(not_found)} genes from gene list provided were not found in the single cell dataset:"
        )
        for gene in not_found:
            print(f"    - {gene}")

    ### Writing output files ###
    sio.mmwrite(f"{output_dir}/subset/matrix.mtx", matrix_subset)
    pd.DataFrame({"gene": [genes[i] for i in gene_indices]}).to_csv(
        f"{output_dir}/subset/genes.tsv", index=False, header=False
    )
