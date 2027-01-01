.PHONY: all combined heatmap sourcedata check clean clean-derived help

PY ?= python3
R  ?= Rscript
LENGTHS := 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24
DISTRIBUTIONS := $(foreach length,$(LENGTHS),data/raw/H3_$(length)AA_unique_distribution.csv)

all: combined sourcedata ## validate inputs, then run the full pipeline

combined: data/derived/provenance_check.txt ## rebuild + verify combined.csv
data/derived/provenance_check.txt: scripts/01_build_combined.py data/raw/combined.csv $(DISTRIBUTIONS)
	$(PY) scripts/01_build_combined.py

heatmap: data/derived/heatmap_matrix_zscore.csv ## clustering + figure
data/derived/heatmap_matrix_zscore.csv: scripts/02_heatmap_pheatmap.R data/raw/combined.csv data/derived/provenance_check.txt
	$(R) scripts/02_heatmap_pheatmap.R

sourcedata: results/SourceData_CDR3_residue_heatmap.xlsx ## Excel workbook + Prism tables
results/SourceData_CDR3_residue_heatmap.xlsx: scripts/03_source_data.py scripts/regions.py data/derived/heatmap_matrix_zscore.csv
	$(PY) scripts/03_source_data.py

check: combined ## verify the partition, the workbook, and equivalence to the original
	$(PY) scripts/regions.py
	$(PY) scripts/verify_source_data.py
	$(R) scripts/04_compare_to_original.R

clean-derived: ## remove generated intermediates, keep results
	rm -f data/derived/*.csv data/derived/*.txt

clean: clean-derived ## remove everything generated
	rm -f results/SourceData_CDR3_residue_heatmap.xlsx
	rm -f results/figures/heatmap_average.png results/figures/heatmap_average.pdf
	rm -f prism/*.csv

help: ## list targets
	@grep -hE '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) \
	  | awk 'BEGIN{FS=":.*?## "}{printf "  \033[36m%-14s\033[0m %s\n", $$1, $$2}'
