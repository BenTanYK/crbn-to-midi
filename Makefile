PACKAGE_NAME := crbn-to-midi
PACKAGE_DIR  := crbn_to_midi

TEST_ARGS := -v --cov=$(PACKAGE_DIR) --cov-report=term --cov-report=xml --junitxml=unit.xml --color=yes

.PHONY: env lint format typecheck test docs docs-serve docs-deploy build

env:
	uv sync
	uv run pre-commit install || true

lint:
	uv run ruff check $(PACKAGE_DIR)

format:
	uv run ruff format $(PACKAGE_DIR)
	uv run ruff check --fix --select I $(PACKAGE_DIR)

typecheck:
	uv run ty check $(PACKAGE_DIR)

test:
	uv run pytest $(TEST_ARGS) $(PACKAGE_DIR)/tests/

docs:
	uv run mkdocs build

docs-serve:
	uv run mkdocs serve

docs-deploy:
ifndef VERSION
	$(error VERSION is not set)
endif
	uv run mike deploy --push --update-aliases $(VERSION)

build:
	uv build
