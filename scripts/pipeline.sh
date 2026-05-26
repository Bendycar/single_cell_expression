#!/bin/bash

# Defaults
ALL_GENES="/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/genes.csv"
CLEANUP=true
TRANSFORM="raw"

Help() {
	echo "Usage: pipeline.sh --mode [heatmap|violin] --input-file FILE --output-dir DIR [options]"
	echo "       pipeline.sh --mode [heatmap|violin] --input-dir DIR --output-dir DIR [options]"
	echo ""
	echo "Provide only one of --input-dir or --input-file"
	echo "This pipeline can handle either a single input list from one experiment, or a directory containing multiple lists"
	echo "In the case of a single list, violin plots will be produced displaying the average expression of all genes in that list"
	echo "and the heatmap will display the expression of every gene in the list"
	echo "In the case of multiple lists, multiple violin plot figures will be produced"
	echo "and a single heatmap figure will be produced, where averages of each list are displayed (similar to violin plot single-list behavior)"

	echo ""
	echo "  --mode               heatmap or violin"
	echo "  --input-file         single gene list file (mutually exclusive with --input-dir)"
	echo "  --input-dir          directory of gene list files (mutually exclusive with --input-file)"
	echo "  --output-dir         where results go"
	echo "  --all-genes          path to full gene list (default: $ALL_GENES)"
	echo "  --transform          (heatmap only) log, percent, or raw (default: raw)"
	echo "  --no-cleanup         keep expression matrix after pipeline completes"
}

while [[ $# -gt 0 ]]; do
	case "$1" in
		--mode)              MODE="$2";              shift 2 ;;
		--input-dir)         INPUT_DIR="$2";         shift 2 ;;
		--input-file)        INPUT_FILE="$2";        shift 2 ;;
		--output-dir)        OUTPUT_DIR="$2";        shift 2 ;;
		--all-genes)         ALL_GENES="$2";         shift 2 ;;
		--transform)         TRANSFORM="$2";         shift 2 ;;
		--no-cleanup)        CLEANUP=false;          shift 1 ;;
		--help)              Help; exit 0 ;;
		*) echo "Unknown option: $1"; exit 1 ;;
	esac
done

error() { Help; echo ""; echo "Error: $1"; exit 1; }

# Check inputs
[[ -z "$MODE" ]]              && error "--mode required"
[[ -z "$OUTPUT_DIR" ]]        && error "--output-dir required"
[[ -n "$INPUT_DIR" && -n "$INPUT_FILE" ]] && error "--input-dir and --input-file are mutually exclusive"
[[ -z "$INPUT_DIR" && -z "$INPUT_FILE" ]] && error "one of --input-dir or --input-file required"

# Launch pipeline
if [[ "$MODE" == "violin" ]]; then
	if [[ "$INPUT_DIR" ]]; then
		: #Case 1: Violin single-input
	elif [[ "$INPUT_FILE" ]]; then
		: # Case 2: Violin multi-input
	else echo "You must provide one of --input-dir or --input-file containing genes of interest"; exit 1

elif [[ "$MODE" == "heatmap" ]]; then
	if [[ "$INPUT_DIR" ]]; then
		if [[ "$TRANSFORM" == "percent" ]]; then
			: # Case 3: Heatmap multi-input percent-transform
		elif [[ "$TRANSFORM" == "log" ]]; then
			: #Case 4: Heatmap multi-input log-transform
		else
			: #Case 5: Heatmap multi-input raw
			
	elif [[ "$INPUT_FILE" ]]; then
		if [[ "$TRANSFORM" == "percent" ]]; then
			: # Case 6: Heatmap single-input percent-transform
		elif [[ "$TRANSFORM" == "log" ]]; then
			: #Case 7: Heatmap single-input log-transform
		else
			: #Case 8: Heatmap single-input raw
	else echo "You must provide one of --input-dir or --input-file containing genes of interest"; exit 1
else
	error "--mode must be 'heatmap' or 'violin'"
fi

$CLEANUP && rm -f expression_matrix.csv
