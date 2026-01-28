#!/usr/bin/env python
from collections import Counter
import scipy.io as sio
import pandas as pd
import argparse


def write_output_report(initial_genes, number_dupes, not_found, gene_indices, duplicated_genes, output_file = "output_report.txt"):
    with open(output_file, "w") as fh:
        fh.write(f"Number of genes in initial list: {initial_genes}\n")
        fh.write(f"Number of duplicated genes removed: {number_dupes}\n")
        fh.write(f"Number of genes not found in single cell atlas: {len(not_found)}\n")
        fh.write(f"Total genes used for analysis: {len(gene_indices)}\n")
        fh.write("\n")
        fh.write("Duplicated genes:\n")
        for gene, count in sorted(duplicated_genes.items()):
            fh.write(f"{gene}: {count} appearances\n")
        fh.write("\n")
        fh.write(f"Genes not found in single cell database:\n")
        for gene in not_found:
            fh.write(f"    - {gene}\n")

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
    genes_of_interest = [g.lower() for g in genes_of_interest]

    ## Tracking how many duplicate genes were removed
    initial_genes = len(genes_of_interest)
    unique_genes = len(set(genes_of_interest))
    number_dupes = initial_genes - unique_genes

    ## Getting breakdown of how many duplications for each duplicate gene
    gene_counts = Counter(genes_of_interest)
    duplicated_genes = {gene: count for gene, count in gene_counts.items() if count > 1}

    genes_of_interest = list(set(genes_of_interest))

    ### Finding indices of genes of interest in genes file, then selecting these from the matrix file ###
    ### We can assume these indices match because that's how 10X files are arranged  ###
    gene_indices = []
    not_found = []

    gene_set = {
        g.lower(): i for i, g in enumerate(genes)
    }  # All genes are made lowercase to ensure case insensitive search
    for gene in genes_of_interest:
        if gene in gene_set:
            gene_indices.append(gene_set[gene])
        else:
            not_found.append(gene)

    matrix_subset = matrix[gene_indices, :]

    if not_found:
        print(
            f"Warning: {len(not_found)} genes from gene list provided were not found in the single cell dataset:"
        )

    if number_dupes > 0:
        print(
            f"Warning: {number_dupes} genes were found to appear multiple times, and were removed from the final data set"
        )
        print(f"{len(gene_indices)} genes remain\n")
        print("See output report for detailed breakdown")

    ### Writing output files ###
    sio.mmwrite(f"{output_dir}/subset/matrix.mtx", matrix_subset)
    pd.DataFrame({"gene": [genes[i] for i in gene_indices]}).to_csv(
        f"{output_dir}/subset/genes.tsv", index=False, header=False
    )

    write_output_report(initial_genes, number_dupes, not_found, gene_indices, duplicated_genes, output_file = "output_report.txt")
