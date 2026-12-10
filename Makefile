# Analisi 1 a piramide: comandi principali. `make help` per l'elenco.
NODE_PATH ?= $(shell npm root -g)
export NODE_PATH

.PHONY: help build check test-ui all clean

help: ## Elenco dei comandi
	@grep -E '^[a-z-]+:.*##' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-9s %s\n", $$1, $$2}'

check: ## Controlli sulle sorgenti (prerequisiti, crocette, soluzioni, file privati)
	python3 tools/checks.py

build: check ## Calcoli SymPy, controllo formule, genera dist/GAL.html
	python3 tools/build.py

test-ui: build ## Test dell'interfaccia con Playwright
	node tools/test_ui.mjs

all: test-ui ## Tutto: controlli, build, test

clean: ## Cancella i file generati
	rm -rf build dist
