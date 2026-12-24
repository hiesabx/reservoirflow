# Developer commands for ReservoirFlow. Run `make` to list them.
# Usage:
# make sync-cpu                                   # set up the environment
# make test ARGS="tests/test_example_7_1.py::test_pressures"
# make docs SPHINXOPTS="-j auto"
# make docs-serve                                 # http://localhost:8000
# make check                                      # lock check, lint, tests

.DEFAULT_GOAL := help

DOCS_SRC   := docs/source
DOCS_BUILD := docs/build
RUN        := uv run --no-sync

# Optional, e.g. make test ARGS="-k pressures" or make docs SPHINXOPTS="-j auto"
ARGS       ?=
SPHINXOPTS ?=
PORT       ?= 8000

.PHONY: help sync sync-cpu sync-docs lock lock-check upgrade \
        test lint format build docs docs-serve docs-clean clean check release

##@ General
help: ## Show available commands
	@awk 'BEGIN {FS = ":.*## "} /^##@ / {printf "\n%s\n", substr($$0, 5)} /^[a-z-]+:.*## / {printf "  %-12s %s\n", $$1, $$2}' $(firstword $(MAKEFILE_LIST))

##@ Environment (uv)
sync: ## Install dev environment (GPU torch on Linux/Windows)
	uv sync

sync-cpu: ## Install dev environment (CPU torch)
	uv sync --no-group gpu --group cpu

sync-docs: ## Install only what the docs need (same as CI)
	uv sync --locked --no-default-groups --group docs --group cpu

lock: ## Update uv.lock after editing pyproject.toml
	uv lock

lock-check: ## Fail if uv.lock is out of date
	uv lock --check

upgrade: ## Upgrade locked versions within allowed ranges
	uv lock --upgrade

##@ Quality and packaging
test: ## Run tests (pass pytest options in ARGS)
	$(RUN) pytest $(ARGS)

lint: ## Check code with Ruff
	uvx ruff check .

format: ## Format code with Ruff
	uvx ruff format .

build: ## Build the package into dist/
	rm -rf dist
	uv build

check: lock-check lint test ## Run lock check, lint and tests

##@ Documentation
docs: export PYVISTA_OFF_SCREEN := true
docs: export PYVISTA_JUPYTER_BACKEND := html
docs: ## Build HTML docs
	$(RUN) sphinx-build -b html $(SPHINXOPTS) $(DOCS_SRC) $(DOCS_BUILD)/html

docs-serve: ## Serve built docs on localhost (set PORT)
	$(RUN) python -m http.server $(PORT) --bind 127.0.0.1 --directory $(DOCS_BUILD)/html

docs-clean: ## Remove built docs and notebook cache
	rm -rf $(DOCS_BUILD)
# rm -f $(DOCS_SRC)/api/reservoirflow.*.rst

##@ Release
clean: docs-clean ## Remove build outputs
	rm -rf dist build

release: ## Tag and push: make release VERSION=0.1.0rc2
	@test -n "$(VERSION)" || { echo "Usage: make release VERSION=x.y.z"; exit 1; }
	@test "$$(git branch --show-current)" = main || { echo "Switch to main first"; exit 1; }
	@test -z "$$(git status --porcelain)" || { echo "Commit or stash your changes first"; exit 1; }
	git pull --ff-only
	git tag -a v$(VERSION) -m "ReservoirFlow $(VERSION)"
	git push origin v$(VERSION)