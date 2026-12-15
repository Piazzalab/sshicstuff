SHELL := /bin/bash
.SHELLFLAGS := -eu -o pipefail -c

ENV_NAME    := sshicstuff_env
YAML        := environment.yml
LOCK_FILE   := conda-lock.yml
PIP_LOCK    := requirements-lock.txt
EXTRAS      := mapping,notebook,dev
OLIGO_URL   ?= https://gitbio.ens-lyon.fr/LBMC/GM/oligo4sshic.git

MAMBA       ?= mamba
CONDA_LOCK  ?= conda-lock
RUN         := $(MAMBA) run -n $(ENV_NAME)

.PHONY: help all env install oligo4sshic update lock env-lock check clean

help:
	@echo "Everything goes into one conda environment: $(ENV_NAME)"
	@echo ""
	@echo "  make all          Full install: env + Python packages + oligo4sshic"
	@echo "  make update       Update an existing environment"
	@echo "  make check        Check that every tool of the workflow runs"
	@echo "  make clean        Remove the environment"
	@echo ""
	@echo "Single steps:"
	@echo "  make env          Create the conda environment from $(YAML)"
	@echo "  make install      Install sshicstuff (editable), hicstuff and parasplit"
	@echo "  make oligo4sshic  Build and install oligo4sshic (probe design)"
	@echo ""
	@echo "Exact versions (linux-64):"
	@echo "  make env-lock     Full install from $(LOCK_FILE) and $(PIP_LOCK)"
	@echo "  make lock         Regenerate both lock files from $(ENV_NAME)"

all: env install oligo4sshic check

env:
	@command -v $(MAMBA) >/dev/null || { echo "$(MAMBA) not found. Please install mamba first."; exit 1; }
	@if $(MAMBA) env list | awk '{print $$1}' | grep -qx "$(ENV_NAME)"; then \
		echo "Environment '$(ENV_NAME)' already exists. Use 'make update', or 'make clean' first."; \
		exit 1; \
	fi
	$(MAMBA) env create -y -n $(ENV_NAME) -f $(YAML)

install:
	$(RUN) pip install -e ".[$(EXTRAS)]"

# Built with the cargo on the PATH, or with one installed in the environment.
oligo4sshic:
	@command -v cargo >/dev/null || $(RUN) which cargo >/dev/null 2>&1 \
		|| $(MAMBA) install -y -n $(ENV_NAME) -c conda-forge rust
	$(RUN) bash -c 'cargo install --locked --force --git $(OLIGO_URL) --root "$$CONDA_PREFIX"'

update:
	$(MAMBA) env update -y -n $(ENV_NAME) -f $(YAML)
	$(MAKE) install oligo4sshic check

check:
	@$(RUN) bash -c 'ok=0; for t in sshicstuff oligo4sshic hicstuff parasplit cooler bowtie2 samtools seqtk; do \
		if command -v $$t >/dev/null; then echo "  ok       $$t"; else echo "  MISSING  $$t"; ok=1; fi; done; exit $$ok'
	@$(RUN) pip check
	@$(RUN) sshicstuff --version

lock:
	@command -v $(CONDA_LOCK) >/dev/null || { echo "$(CONDA_LOCK) not found. Run: pip install conda-lock"; exit 1; }
	$(CONDA_LOCK) lock --file $(YAML) --platform linux-64 --lockfile $(LOCK_FILE)
	$(RUN) pip freeze --exclude-editable --exclude pip --exclude wheel | grep -v " @ file://" > $(PIP_LOCK)

env-lock:
	@command -v $(CONDA_LOCK) >/dev/null || { echo "$(CONDA_LOCK) not found. Run: pip install conda-lock"; exit 1; }
	$(CONDA_LOCK) install -n $(ENV_NAME) $(LOCK_FILE)
	$(RUN) pip install -r $(PIP_LOCK)
	$(RUN) pip install --no-deps -e .
	$(MAKE) oligo4sshic check

clean:
	$(MAMBA) env remove -n $(ENV_NAME) -y
