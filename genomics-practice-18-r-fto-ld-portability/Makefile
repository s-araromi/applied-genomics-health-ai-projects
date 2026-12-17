.PHONY: plan run reproduce test verify
plan:
	Rscript run_pipeline.R --dry-run
run:
	Rscript run_pipeline.R
reproduce:
	Rscript run_pipeline.R --force
test:
	Rscript tests/test_analysis.R
	Rscript tests/test_workflow.R
verify:
	python3 verify_results.py
