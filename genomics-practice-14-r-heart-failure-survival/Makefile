.PHONY: setup analyze test retrieve
setup:
	Rscript --vanilla setup.R
analyze:
	Rscript --vanilla analyze_survival.R
test:
	Rscript --vanilla tests/test_survival.R
retrieve:
	python3 retrieve_data.py
