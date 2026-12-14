# Sphinx supplies the builders and their help text.
SPHINXBUILD ?= sphinx-build
BUILDDIR ?= _build

.PHONY: help Makefile
help:
	@$(SPHINXBUILD) -M help . "$(BUILDDIR)" $(SPHINXOPTS)

%: Makefile
	@$(SPHINXBUILD) -M $@ . "$(BUILDDIR)" $(SPHINXOPTS)
