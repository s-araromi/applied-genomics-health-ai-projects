# Run from this project directory. Requires R >=4.3 and Python >=3.10.
.PHONY: plan run reproduce test verify retrieve
plan:
	Rscript run_pipeline.R --dry-run
run:
	Rscript run_pipeline.R
reproduce:
	Rscript run_pipeline.R --force
test:
	Rscript tests/test_analysis.R
	Rscript tests/test_workflow.R
	python3 -m unittest discover -s tests -v
verify:
	python3 verify_results.py
retrieve:
	python3 retrieve_data.py
