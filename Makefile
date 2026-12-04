PYTHON ?= python3
PORT ?= 8501

.PHONY: setup pipeline dashboard test clean

## Install Python dependencies
setup:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt

## Build the database and run Parts 2-4 (writes cell_counts.db and outputs/)
pipeline:
	$(PYTHON) run_pipeline.py

## Start the Streamlit dashboard on port $(PORT); builds the database first if needed
dashboard:
	@if [ ! -f cell_counts.db ]; then $(PYTHON) run_pipeline.py; fi
	$(PYTHON) -m streamlit run dashboard/app.py \
		--server.port $(PORT) --server.address 0.0.0.0 --server.headless true

## Quick checks on the database and analysis
test:
	$(PYTHON) -m pytest -q tests

clean:
	rm -f cell_counts.db
	rm -rf outputs/*.csv outputs/*.png outputs/*.txt .pytest_cache
