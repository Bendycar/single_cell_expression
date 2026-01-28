#!/usr/bin/env python
from collections import Counter
import scipy.io as sio
import pandas as pd
import argparse


def count_duplicates(genes_of_interest):
    initial_genes = len(genes_of_interest)
    unique_genes = len(set(genes_of_interest))
    number_dupes = initial_genes - unique_genes

    ## Getting breakdown of how many duplications for each duplicate gene
    gene_counts = Counter(genes_of_interest)
    duplicated_genes = {gene: count for gene, count in gene_counts.items() if count > 1}

    return initial_genes, number_dupes, duplicated_genes

def print_filtering_warnings(not_found, number_dupes, gene_indices):
    if not_found:
        print(
            f"Warning: {len(not_found)} genes from gene list provided were not found in the single cell dataset:"
        )
        print("See output report for list of genes removed from list for analysis")

    if number_dupes > 0:
        print(
            f"Warning: {number_dupes} genes were found to appear multiple times, and were removed from the final data set"
        )
        print(f"{len(gene_indices)} genes remain\n")
        print("See output report for detailed breakdown")

def subset_matrix(genes, matrix, genes_of_interest):
    gene_indices = []
    not_found = []
    genes_of_interest = list(set(genes_of_interest))

    gene_set = {
        g.lower(): i for i, g in enumerate(genes)
    }  # All genes are made lowercase to ensure case insensitive search
    for gene in genes_of_interest:
        if gene in gene_set:
            gene_indices.append(gene_set[gene])
        else:
            not_found.append(gene)

    matrix_subset = matrix[gene_indices, :]

    return gene_indices, not_found, matrix_subset

def load_inputs(data_dir, genes_of_interest):
    matrix = sio.mmread(f"{data_dir}/matrix.mtx").tocsr()  # type: ignore
    # The .tocsr() method is needed in order for the slicing operation later on (matrix_subset = matrix[gene_indices, :]) to work

    genes = pd.read_csv(f"{data_dir}/genes.tsv", header=None)[
        0
    ].tolist()  # Captures list of genes in the first column -- this will not work if the file is organized differently!
    # This should work with no problem because the format of gene lists from a single-cell sequencing run should be standardized

    genes_of_interest = pd.read_csv(genes_of_interest)
    genes_of_interest = genes_of_interest.iloc[
        :, 0
    ].tolist()  # Same as above, but this assumes there IS a header line
    genes_of_interest = [g.lower() for g in genes_of_interest]
    return matrix, genes, genes_of_interest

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

def write_output_files(output_dir, matrix_subset, gene_indices, genes):
    sio.mmwrite(f"{output_dir}/subset/matrix.mtx", matrix_subset)
    pd.DataFrame({"gene": [genes[i] for i in gene_indices]}).to_csv(
        f"{output_dir}/subset/genes.tsv", index=False, header=False
    )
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

    # Step 1: Load 10X data matrix and gene list from data_dir, and list of genes of interest from provided csv
    matrix, genes, genes_of_interest = load_inputs(data_dir, genes_of_interest)

    #TODO: Add better way to validate or otherwise make inputting the gene list easier

    # Step 2: Count duplicate genes in input file to report in output_report.txt
    # Note: Duplicate genes are not actually removed in ths step -- that happens within the subset_matrix function
    initial_genes, number_dupes, duplicated_genes = count_duplicates(genes_of_interest)

    # Step 3: The whole point of this script, produces a reduced 10X matrix only containing the genes of interest
    gene_indices, not_found, matrix_subset = subset_matrix(genes, matrix, genes_of_interest)

    # Step 4: Print a message if we have any genes not found in the 10X matrix, or any duplicates that were removed
    # Note: The detailed information about this is found in the output report, this is just a heads up
    print_filtering_warnings(not_found, number_dupes, gene_indices)

    # Step 5: Write the output report and subset matrix, which is used by the R script later in this pipeline
    write_output_files(output_dir, matrix_subset, gene_indices, genes)
    write_output_report(initial_genes, number_dupes, not_found, gene_indices, duplicated_genes, output_file = "output_report.txt")
