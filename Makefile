PYTHON ?= python3
PDFLATEX ?= pdflatex
MANUSCRIPT := manuscript/conditional_dlp_extensions

.PHONY: verify pdf clean

verify:
	@mkdir -p build
	$(PYTHON) scripts/verify_presentations.py > build/presentation_checks.json
	diff -u results/presentation_checks.json build/presentation_checks.json
	@printf '%s\n' 'All seven exact presentation checks passed.'

pdf:
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=manuscript $(MANUSCRIPT).tex
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=manuscript $(MANUSCRIPT).tex

clean:
	rm -f $(MANUSCRIPT).aux $(MANUSCRIPT).log $(MANUSCRIPT).out $(MANUSCRIPT).toc $(MANUSCRIPT).fls $(MANUSCRIPT).fdb_latexmk
