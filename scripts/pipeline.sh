#!/bin/bash

## CLI Options:
# Heatmap or violin (--mode)
# Directory or single input (can have two mutually exclusive input options which triggers the script)
# Cleanup option: Delete expression matrix once pipeline is done. Should default to True, but in some cases we might want to keep it to inspect the input data
# For heatmaps: Log transformation, percentage by gene transformation, raw
#
#Other inputs: Same as violin or heatmap pipeline.
# all_genes: Should basically never change but I want flexiblity, can I hardcode a default path then allow the option?
# genes_of_interest: Core input, list of genes we care about
# output_dir: Where results go

# Defaults
ALL_GENES="/default/path/to/genes.csv"
CLEANUP=true

Help() {
	echo "Usage: pipeline.sh --mode [heatmap|violin] --genes-of-interest FILE --output-dir DIR [options]"
	echo "  --mode               heatmap or violin"
	echo "  --input-dir          process all files in directory (mutually exclusive with --input-file)"
	echo "  --input-file         process a single file (mutually exclusive with --input-dir)"
	echo "  --genes-of-interest  list of genes to analyze"
	echo "  --output-dir         where results go"
	echo "  --all-genes          path to full gene list (default: $ALL_GENES)"
	echo "  --transform          (heatmap only) log, pct, or raw"
	echo "  --no-cleanup         keep expression matrix after pipeline completes"
}

while [[ $# -gt 0 ]]; do
	case "$1" in
		--mode)              MODE="$2";              shift 2 ;;
		--input-dir)         INPUT_DIR="$2";         shift 2 ;;
		--input-file)        INPUT_FILE="$2";        shift 2 ;;
		--genes-of-interest) GENES_OF_INTEREST="$2"; shift 2 ;;
		--output-dir)        OUTPUT_DIR="$2";        shift 2 ;;
		--all-genes)         ALL_GENES="$2";         shift 2 ;;
		--transform)         TRANSFORM="$2";         shift 2 ;;
		--no-cleanup)        CLEANUP=false;          shift 1 ;;
		--help)              Help; exit 0 ;;
		*) echo "Unknown option: $1"; exit 1 ;;
	esac
done

# Validate
[[ -z "$MODE" ]]              && echo "Error: --mode required" && exit 1
[[ -z "$GENES_OF_INTEREST" ]] && echo "Error: --genes-of-interest required" && exit 1
[[ -z "$OUTPUT_DIR" ]]        && echo "Error: --output-dir required" && exit 1
[[ -n "$INPUT_DIR" && -n "$INPUT_FILE" ]] && echo "Error: --input-dir and --input-file are mutually exclusive" && exit 1
[[ -z "$INPUT_DIR" && -z "$INPUT_FILE" ]] && echo "Error: one of --input-dir or --input-file required" && exit 1

# Dispatch
if [[ "$MODE" == "violin" ]]; then
	: # TODO
elif [[ "$MODE" == "heatmap" ]]; then
	[[ -z "$TRANSFORM" ]] && echo "Error: --transform required for heatmap mode" && exit 1
	: # TODO
else
	echo "Error: --mode must be 'heatmap' or 'violin'"
	exit 1
fi

$CLEANUP && rm -f expression_matrix.csv
