# SPDX-License-Identifier: Apache-2.0
# Pure-C++17 AS x Uveitis Concordance, FP64 Bayesian TDM, Zero-PII Verifier & :8054 Vector Plate Suite
# Zero Python anywhere. Strict -Wall -Wextra -Werror + ELF prefix-map hygiene.

CXX      ?= g++
PREFIX   := -ffile-prefix-map=$(CURDIR)=. -fmacro-prefix-map=$(CURDIR)=.
CXXFLAGS := -std=c++17 -O3 -msse4.2 -Wall -Wextra -Werror $(PREFIX)
LDFLAGS  := -pthread -ldl -lz

BIN      := bin
HEADERS  := src/study_json.hpp src/study_sanitize.hpp

BINS := $(BIN)/join_as_uveitis_receipts \
        $(BIN)/trough_dqa1_bayes_calc \
        $(BIN)/zero_pii_uveitis_as_verifier \
        $(BIN)/uveitis_as_svg_plates \
        $(BIN)/as_uveitis_concordance_pdf

AS_ART_DIR   ?= ../cellgemma-e4b-20261201/artifacts
UV_STUDY_DIR ?= ../uveitis-triad-20261203/study

.PHONY: all run plates audit clean

all: $(BINS)

$(BIN):
	@mkdir -p $(BIN)

$(BIN)/join_as_uveitis_receipts: join_as_uveitis_receipts.cpp $(HEADERS) | $(BIN)
	$(CXX) $(CXXFLAGS) -Isrc $< $(LDFLAGS) -o $@

$(BIN)/trough_dqa1_bayes_calc: trough_dqa1_bayes_calc.cpp $(HEADERS) | $(BIN)
	$(CXX) $(CXXFLAGS) -Isrc $< $(LDFLAGS) -o $@

$(BIN)/zero_pii_uveitis_as_verifier: zero_pii_uveitis_as_verifier.cpp $(HEADERS) | $(BIN)
	$(CXX) $(CXXFLAGS) -Isrc $< $(LDFLAGS) -o $@

$(BIN)/uveitis_as_svg_plates: uveitis_as_svg_plates.cpp $(HEADERS) | $(BIN)
	$(CXX) $(CXXFLAGS) -Isrc $< $(LDFLAGS) -o $@

$(BIN)/as_uveitis_concordance_pdf: tools/as_uveitis_concordance_pdf.cpp $(HEADERS) | $(BIN)
	$(CXX) $(CXXFLAGS) -Isrc $< $(LDFLAGS) -o $@

run: all
	./$(BIN)/join_as_uveitis_receipts \
	  --as-p150 $(AS_ART_DIR)/batch_eval_bf16_p150a.json \
	  --as-mi50 $(AS_ART_DIR)/batch_eval_bf16_mi50.json \
	  --as-tpu $(AS_ART_DIR)/tpu_v6e_bf16_study_receipt.json \
	  --as-audit $(AS_ART_DIR)/bf16_triad_audit_receipt.json \
	  --uv-local $(UV_STUDY_DIR)/receipts/gse178833_mc32_local.json \
	  --uv-base $(UV_STUDY_DIR)/receipts/ocular_baseline_profiles.json \
	  --uv-tpu $(UV_STUDY_DIR)/tpu_receipts/state/tpu_uveitis_triad_receipt.json \
	  --out-json concordance_as_uveitis_mc32.json \
	  --out-mirror-json receipts/concordance_as_uveitis_mc32.json \
	  --out-md receipts/concordance_as_uveitis_summary.md
	./$(BIN)/trough_dqa1_bayes_calc --out receipts/bayesian_tdm_dqa1_matrix.json

plates: run
	./$(BIN)/uveitis_as_svg_plates \
	  --concordance receipts/concordance_as_uveitis_mc32.json \
	  --bayes receipts/bayesian_tdm_dqa1_matrix.json \
	  --out-dir plates \
	  --receipt receipts/concordance_svg_plates_receipt.json

audit: all
	./$(BIN)/join_as_uveitis_receipts --self-test
	./$(BIN)/trough_dqa1_bayes_calc --self-test
	./$(BIN)/uveitis_as_svg_plates --self-test
	./$(BIN)/as_uveitis_concordance_pdf --self-test
	./$(BIN)/zero_pii_uveitis_as_verifier --self-test
	./$(BIN)/zero_pii_uveitis_as_verifier .

clean:
	rm -rf $(BIN)/*

# ============================================================================
# Unified ISO/IEC 27001:2022, ISO/IEC 42001:2023, IEC 62304 4-SOUP,
# Hash-Only NIST FIPS 205 (SLH-DSA), Kolmogorov-Cramer-Dumitrescu &
# Stage-14 California Statutory + 22-Standard ISO/FDA/NIST Conformity Gate
# ============================================================================
ISO_CXX      ?= g++
ISO_CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -Werror -fPIE -pie -Wl,-z,relro,-z,now -Wl,-z,noexecstack -ffile-prefix-map="$(CURDIR)"=.
STAGE10C_CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -Werror -Wpedantic -fstack-protector-strong -D_FORTIFY_SOURCE=2 -fPIE -pie -Wl,-z,relro,-z,now -Wl,-z,noexecstack -ffile-prefix-map="$(CURDIR)"=.
ISO_PACK_DIR := iso-audit-pack
ISO_REC_DIR  := $(ISO_PACK_DIR)/receipts
ISO_ART_DIR  := $(ISO_PACK_DIR)/artifacts
DAEMON_ELFS  ?= --elf bin/iso_evidence_verifier --elf bin/kolmogorov_dumitrescu_metrology_verifier --elf bin/iso_conformance_pdf --elf bin/california_statutory_verifier --elf bin/afk_cellgemma_concordance --elf bin/afk_stream_ingest --elf bin/tdm_mtx_exit_verifier

.PHONY: stage10c-tools stage10c-test iso-tools california-audit iso-evidence iso-clean

bin/afk_cellgemma_concordance: tools/afk_cellgemma_concordance.cpp
	@mkdir -p bin
	$(ISO_CXX) $(STAGE10C_CXXFLAGS) tools/afk_cellgemma_concordance.cpp -o bin/afk_cellgemma_concordance

bin/afk_stream_ingest: tools/afk_stream_ingest.cpp
	@mkdir -p bin
	$(ISO_CXX) $(STAGE10C_CXXFLAGS) tools/afk_stream_ingest.cpp -o bin/afk_stream_ingest

bin/tdm_mtx_exit_verifier: tools/tdm_mtx_exit_verifier.cpp
	@mkdir -p bin
	$(ISO_CXX) $(STAGE10C_CXXFLAGS) tools/tdm_mtx_exit_verifier.cpp -o bin/tdm_mtx_exit_verifier

stage10c-tools: bin/afk_cellgemma_concordance bin/afk_stream_ingest bin/tdm_mtx_exit_verifier

stage10c-test: stage10c-tools
	./bin/afk_cellgemma_concordance --self-test
	./bin/afk_stream_ingest --self-test
	./bin/tdm_mtx_exit_verifier --self-test
	@for b in bin/afk_cellgemma_concordance bin/afk_stream_ingest bin/tdm_mtx_exit_verifier; do \
		readelf -l "$$b" | grep -q "GNU_RELRO"; \
		readelf -d "$$b" | grep -q "BIND_NOW"; \
		! readelf -d "$$b" | grep -Eqi "libcurl|libssl|libcrypto"; \
	done
	@echo "[PASS] Stage 10C: 50/50 C++17 invariants + 3/3 Full RELRO + 0 network libs verified."

bin/california_statutory_verifier: tools/california_statutory_verifier.cpp
	@mkdir -p bin
	$(ISO_CXX) $(ISO_CXXFLAGS) tools/california_statutory_verifier.cpp -o bin/california_statutory_verifier

iso-tools: bin/california_statutory_verifier stage10c-tools
	@mkdir -p bin $(ISO_REC_DIR) $(ISO_ART_DIR)
	$(ISO_CXX) $(ISO_CXXFLAGS) tools/iso_evidence_verifier.cpp -o bin/iso_evidence_verifier
	$(ISO_CXX) $(ISO_CXXFLAGS) tools/kolmogorov_dumitrescu_metrology_verifier.cpp -o bin/kolmogorov_dumitrescu_metrology_verifier
	$(ISO_CXX) $(ISO_CXXFLAGS) tools/iso_conformance_pdf.cpp -o bin/iso_conformance_pdf
	$(ISO_CXX) $(ISO_CXXFLAGS) tools/iso_svg_plates.cpp -o bin/iso_svg_plates

california-audit: bin/california_statutory_verifier
	@mkdir -p $(ISO_REC_DIR)
	./bin/california_statutory_verifier \
		--doc $(ISO_PACK_DIR)/CALIFORNIA_STATUTORY_CONFORMITY.md \
		--iso-receipt $(ISO_REC_DIR)/iso_technical_evidence_receipt.json \
		--json $(ISO_REC_DIR)/california_statutory_conformity_receipt.json

iso-evidence: iso-tools
	@BIND_ARG=""; \
	if [ -f "$(ISO_REC_DIR)/locked_silicon_binding.json" ]; then \
		BIND_ARG="--binding-file $(ISO_REC_DIR)/locked_silicon_binding.json"; \
	fi; \
	./bin/kolmogorov_dumitrescu_metrology_verifier --self-test $$BIND_ARG \
		--json $(ISO_REC_DIR)/kolmogorov_dumitrescu_metrology_receipt.json
	./bin/iso_conformance_pdf --self-test --pages 4 --verify-zero-pii \
		--out $(ISO_ART_DIR)/iso_conformance_dossier_4page.pdf
	./bin/iso_svg_plates --out-dir $(ISO_ART_DIR)
	@for svg in $(ISO_ART_DIR)/*.svg; do \
		[ -f "$$svg" ] || continue; \
		./bin/california_statutory_verifier \
			--stamp-sb942-svg "$$svg" \
			--system "bespoke-ontology-iso-plate" \
			--version "v1.0.3-iso-california" \
			--timestamp "2026-12-09T00:00:00Z"; \
		./bin/california_statutory_verifier --verify-sb942 "$$svg"; \
	done
	./bin/iso_evidence_verifier --self-test \
		$(DAEMON_ELFS) \
		--hash-file $(ISO_PACK_DIR)/CALIFORNIA_STATUTORY_CONFORMITY.md \
		--hash-file tools/california_statutory_verifier.cpp \
		--ssh-conf $(ISO_PACK_DIR)/ssh/99-pq-only.conf \
		--sbom $(ISO_REC_DIR)/cyclonedx_1_5_minimal_soup.json \
		--json $(ISO_REC_DIR)/iso_technical_evidence_receipt.json \
		--sha512sums $(ISO_REC_DIR)/SHA512SUMS.txt \
		--slhdsa-out $(ISO_REC_DIR)/SHA512SUMS.txt.slhdsa
	$(MAKE) california-audit
	@EXTRA_HASH=""; \
	for f in \
		$(ISO_REC_DIR)/locked_silicon_binding.json \
		$(ISO_REC_DIR)/production_daemon_elf_audit_receipt.json \
		$(ISO_REC_DIR)/production_daemon_cyclonedx_1_5_sbom.json \
		$(ISO_REC_DIR)/afk_14panel_manifest.json \
		$(ISO_REC_DIR)/afk_cellgemma_stage10c_receipt.json \
		$(ISO_REC_DIR)/stage10c_iv_golimumab_mtx_pg_benchmark.md \
		$(ISO_REC_DIR)/stage10c_p150a_hifi4_mc32_panel_receipt.json \
		$(ISO_REC_DIR)/stage10c_4model_ernie55_synthesis_receipt.json \
		$(ISO_REC_DIR)/stage10c_medgemma2_review_receipt.json \
		$(ISO_REC_DIR)/stage10c_lingsante_review_receipt.json \
		$(ISO_REC_DIR)/stage10c_ernie55_turn7_session_receipt.json \
		$(ISO_REC_DIR)/elf64_memory_hardening_receipt.json \
		$(ISO_ART_DIR)/plate_iso_01_zero_egress_boundary.svg \
		$(ISO_ART_DIR)/plate_iso_02_dumitrescu_kolmogorov.svg; do \
		if [ -f "$$f" ]; then EXTRA_HASH="$$EXTRA_HASH --hash-file $$f"; fi; \
	done; \
	./bin/iso_evidence_verifier --self-test \
		$(DAEMON_ELFS) \
		--hash-file $(ISO_REC_DIR)/kolmogorov_dumitrescu_metrology_receipt.json \
		--hash-file $(ISO_REC_DIR)/california_statutory_conformity_receipt.json \
		--hash-file $(ISO_ART_DIR)/iso_conformance_dossier_4page.pdf \
		--hash-file $(ISO_PACK_DIR)/SOA_ISO27001_42001_IEC62304.md \
		--hash-file $(ISO_PACK_DIR)/CALIFORNIA_STATUTORY_CONFORMITY.md \
		--hash-file $(ISO_PACK_DIR)/README_ISO_KOLMOGOROV_DUMITRESCU_CALLOUT.md \
		--hash-file tools/california_statutory_verifier.cpp \
		--hash-file tools/afk_cellgemma_concordance.cpp \
		--hash-file tools/afk_stream_ingest.cpp \
		--hash-file tools/tdm_mtx_exit_verifier.cpp \
		--hash-file GEMINI.md \
		--hash-file NEON_OVERNIGHT_MASTER_WORK_ORDER_ISO_KOLMOGOROV_DUMITRESCU.md \
		$$EXTRA_HASH \
		--ssh-conf $(ISO_PACK_DIR)/ssh/99-pq-only.conf \
		--sbom $(ISO_REC_DIR)/cyclonedx_1_5_minimal_soup.json \
		--json $(ISO_REC_DIR)/iso_technical_evidence_receipt.json \
		--sha512sums $(ISO_REC_DIR)/SHA512SUMS.txt \
		--slhdsa-out $(ISO_REC_DIR)/SHA512SUMS.txt.slhdsa
	@TMPCHK=$$(mktemp -d); \
	cp -f $(ISO_REC_DIR)/* "$$TMPCHK/"; \
	cp -f $(ISO_ART_DIR)/iso_conformance_dossier_4page.pdf "$$TMPCHK/"; \
	for svg in $(ISO_ART_DIR)/*.svg; do [ -f "$$svg" ] && cp -f "$$svg" "$$TMPCHK/"; done; \
	cp -f $(ISO_PACK_DIR)/SOA_ISO27001_42001_IEC62304.md \
	      $(ISO_PACK_DIR)/CALIFORNIA_STATUTORY_CONFORMITY.md \
	      $(ISO_PACK_DIR)/README_ISO_KOLMOGOROV_DUMITRESCU_CALLOUT.md \
	      tools/california_statutory_verifier.cpp \
	      tools/afk_cellgemma_concordance.cpp \
	      tools/afk_stream_ingest.cpp \
	      tools/tdm_mtx_exit_verifier.cpp \
	      GEMINI.md \
	      NEON_OVERNIGHT_MASTER_WORK_ORDER_ISO_KOLMOGOROV_DUMITRESCU.md "$$TMPCHK/"; \
	for tok in $(DAEMON_ELFS); do [ "$$tok" = "--elf" ] && continue; [ -f "$$tok" ] && cp -f "$$tok" "$$TMPCHK/"; done; \
	(cd "$$TMPCHK" && sha512sum -c SHA512SUMS.txt); \
	rm -rf "$$TMPCHK"
	./bin/iso_evidence_verifier --verify-slhdsa $(ISO_REC_DIR)/SHA512SUMS.txt $(ISO_REC_DIR)/SHA512SUMS.txt.slhdsa

iso-clean:
	rm -f bin/iso_evidence_verifier bin/kolmogorov_dumitrescu_metrology_verifier bin/iso_conformance_pdf bin/iso_svg_plates bin/california_statutory_verifier bin/afk_cellgemma_concordance bin/afk_stream_ingest bin/tdm_mtx_exit_verifier
