#!/bin/bash

# Defaults
CLEANUP=true
TRANSFORM="raw"
SPECIES="mouse" # Default to mouse so existing calls that omit --species keep working
REGION="cb"
MIN_EXPRESSION=10 # Genes with fewer total counts than this across all cells are removed
OUTPUT+DIR="." # Defaults to current directory

Help() {
	echo "Usage: main.sh --mode [heatmap|violin] --input-file FILE --output-dir DIR [options]"

	echo ""
	echo "  --mode               heatmap or violin"
	echo "  --region             which ABC Atlas region. Currently only cerebellum ("cb") is supported (default)"
	echo "  --input-file         list of genes from bulk RNA-seq experiment"
	echo "  --output-dir         where results go. Default: The current directory"
	echo "  --transform          log, percent (heatmap only), or raw (default: raw)"
	echo "  --species            species of the input data: mouse or human (default: mouse)"
	echo "  --min-expression     remove genes with fewer total counts than this across all cells (default: 10)"
	echo "  --cleanup     delete the large expression matrix after running. Default true, only set to false if debugging"
}

# Verify this 
while [[ $# -gt 0 ]]; do
	case "$1" in
		--mode)              MODE="$2";              shift 2 ;;
		--region)        REGION="$2";         shift 2 ;;
		--input-file)        INPUT_FILE="$2";        shift 2 ;;
		--output-dir)        OUTPUT_DIR="$2";        shift 2 ;;
		--transform)         TRANSFORM="$2";         shift 2 ;;
		--species)           SPECIES="$2";           shift 2 ;;
		--min-expression)    MIN_EXPRESSION="$2";    shift 2 ;;
		--cleanup)    	CLEANUP="$2";    shift 2 ;;
		--help)              Help; exit 0 ;;
		*) echo "Unknown option: $1"; exit 1 ;;
	esac
done

error() { Help; echo ""; echo "Error: $1"; exit 1; }

# Check inputs
[[ -z "$MODE" ]]              && error "--mode required"
[[ -z "$OUTPUT_DIR" ]]        && error "--output-dir required"
[[ -z "$INPUT_FILE" ]] && error "--input-file required"
[[ "$CLEANUP" == true || "$CLEANUP" == false ]] || error "--cleanup must be true or false (or omitted)"

OUTPUT_DIR="$(realpath -m "$OUTPUT_DIR")"
INPUT_FILE="$(realpath -m "$INPUT_FILE")"
mkdir -p "$OUTPUT_DIR"/logs

# Launch pipeline

if [[ "$MODE" == "violin" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/violin_"$REGION"_"$TRANSFORM".log" \
			/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/violin_plots.sh \
			"$REGION" \
			"$OUTPUT_DIR" \
			"$INPUT_FILE" \
			"$TRANSFORM" \
			"$SPECIES" \
			"$CLEANUP" \
			"$MIN_EXPRESSION"

elif [[ "$MODE" == "heatmap" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/heatmap_"$REGION"_"$TRANSFORM".log" /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/heatmap_single_input.sh \
		"$REGION" \
		"$OUTPUT_DIR" \
		"$INPUT_FILE" \
		"$TRANSFORM" \
		"$SPECIES" \
		"$CLEANUP" \
		"$MIN_EXPRESSION"
else
	error "--mode must be 'heatmap' or 'violin'"
fi

