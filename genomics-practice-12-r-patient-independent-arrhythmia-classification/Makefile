.PHONY: test analyze retrieve rebuild

test:
	Rscript --vanilla tests/test_project12.R

analyze:
	Rscript --vanilla analyze_arrhythmia.R

retrieve:
	python3 retrieve_source_data.py

rebuild:
	Rscript --vanilla build_features.R data/raw data/beat_features_rebuilt.csv.gz
