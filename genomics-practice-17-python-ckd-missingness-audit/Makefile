# Execute from the project directory after installing requirements.txt.
.PHONY: plan run reproduce test verify retrieve
plan:
	python3 run_pipeline.py --dry-run
run:
	python3 run_pipeline.py
reproduce:
	python3 run_pipeline.py --force
test:
	python3 -m unittest discover -s tests -v
verify:
	python3 verify_results.py
retrieve:
	python3 retrieve_data.py
