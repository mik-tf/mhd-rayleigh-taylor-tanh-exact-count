PYTHON ?= python3
MDTEXPDF ?= mdtexpdf
PAPER_PDF := mhd-rayleigh-taylor-tanh-exact-count.pdf
PUBLIC_INPUTS := README.md Makefile PROVENANCE.md references.bib paper.md $(PAPER_PDF) \
	intro/intro.md intro/intro.pdf intro/figures/make_intro_figures.py \
	intro/figures/fig1_rt_tanh_intro.pdf intro/figures/fig1_rt_tanh_intro.png \
	figures/make_figures.py figures/fig1_count_and_sandwich.pdf figures/fig1_count_and_sandwich.png \
	figures/fig2_modes_and_limits.pdf figures/fig2_modes_and_limits.png \
	code/verify_mhd_rt.c code/run_c99.sh code/verify_mhd_rt.py \
	scripts/verify_50digit.py \
	lean/AxiomsCheck.lean lean/Challenge.lean lean/MhdRtTanh.lean lean/lakefile.toml lean/lean-toolchain \
	lean/MhdRtTanh/Basic.lean lean/MhdRtTanh/Theorems.lean \
	results/c99_certify.txt results/c99_gcc13.txt results/verify_exact.txt \
	results/verify_50digit.txt results/boundary_scan.txt results/verify_sabotage.txt \
	results/sympy_checks.txt results/lean_check.txt

.PHONY: all c99 check mpmath scan sabotage figures pdf lean sums verify-sums clean

all: c99 check mpmath scan sabotage figures pdf

c99:
	@mkdir -p results
	bash code/run_c99.sh | tee results/c99_certify.txt > code/c99_certify.log || { rm -f results/c99_certify.txt code/c99_certify.log; exit 1; }
	@tail -n 8 results/c99_certify.txt

check:
	@mkdir -p results
	$(PYTHON) -I code/verify_mhd_rt.py --exact > results/verify_exact.txt || { rm -f results/verify_exact.txt; exit 1; }
	@tail -n 3 results/verify_exact.txt

mpmath:
	@mkdir -p results
	$(PYTHON) -I scripts/verify_50digit.py --mpmath --limits --sabotage > results/verify_50digit.txt || { rm -f results/verify_50digit.txt; exit 1; }
	@tail -n 5 results/verify_50digit.txt

scan:
	@mkdir -p results
	$(PYTHON) -I code/verify_mhd_rt.py --scan > results/boundary_scan.txt || { rm -f results/boundary_scan.txt; exit 1; }
	@tail -n 3 results/boundary_scan.txt

sabotage:
	@mkdir -p results
	$(PYTHON) -I code/verify_mhd_rt.py --sabotage > results/verify_sabotage.txt || { rm -f results/verify_sabotage.txt; exit 1; }
	@tail -n 3 results/verify_sabotage.txt

figures:
	$(PYTHON) -I figures/make_figures.py
	$(PYTHON) -I intro/figures/make_intro_figures.py

pdf: $(PAPER_PDF) intro/intro.pdf

$(PAPER_PDF): paper.md $(wildcard figures/*.pdf)
	$(MDTEXPDF) convert --read-metadata $< $@ < /dev/null

intro/intro.pdf: intro/intro.md $(wildcard intro/figures/*.pdf)
	cd intro && $(MDTEXPDF) convert --read-metadata intro.md intro.pdf < /dev/null

lean:
	cd lean && lake build && lake env lean AxiomsCheck.lean && ulimit -s unlimited && lake env leanchecker MhdRtTanh

sums:
	printf '%s\n' $(PUBLIC_INPUTS) | LC_ALL=C sort | xargs sha256sum > results/SHA256SUMS

verify-sums:
	sha256sum -c --quiet results/SHA256SUMS

clean:
	rm -f $(PAPER_PDF) intro/intro.pdf
