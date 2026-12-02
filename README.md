# Bulk RNA-Seq: Differential Expression & Pathway Enrichment

*Lockfile-reproducible bulk RNA-seq workflow: read QC, splice-aware alignment and transcript quantification, `DESeq2` differential expression with LFC shrinkage, and pathway enrichment (`clusterProfiler` ORA/GSEA), validated against MAQC/SEQC2 reference samples.*

---

## Overview

Differential expression is the most common RNA-seq analysis, and also the easiest to get subtly wrong (wrong design formula, unshrunk fold changes, enrichment against the wrong background). This repository builds a **Snakemake + Pixi** pipeline with checks at each step:

1. **QC & Trimming:** `fastp` per sample, aggregated with `MultiQC`.
2. **Alignment (QC branch):** `STAR` 2-pass alignment for BAM-level QC (`RSeQC` strandedness, gene-body coverage, `Qualimap`).
3. **Quantification:** `Salmon` selective alignment with GC/sequence-bias correction against a decoy-aware transcriptome; `tximport` to gene level.
4. **Differential Expression:** `DESeq2` with a configurable design formula, `apeglm` LFC shrinkage, independent filtering and sample-level QC (PCA, sample distance heatmaps, Cook's outliers).
5. **Pathway Analysis:** `clusterProfiler` over-representation (GO, KEGG, Reactome) with the correct expressed-gene background, plus pre-ranked GSEA on shrunken LFC.
6. **Validation:** fold-change accuracy against MAQC qPCR on the UHRR vs. HBRR titration; recovery of the known dexamethasone response in the `airway` dataset.

---

## Pipeline Architecture

```text
FASTQ (paired-end, stranded)
  │
  ▼
[fastp ─► MultiQC]
  │
  ├──► [STAR 2-pass ─► RSeQC / Qualimap]           (QC branch)
  │
  ▼
[Salmon --gcBias --seqBias (decoy-aware index)]
  │
  ▼
[tximport ─► DESeq2 (design from config) ─► apeglm shrinkage]
  │
  ├──► [PCA · sample heatmaps · MA / volcano plots]
  ▼
[clusterProfiler ORA (GO/KEGG/Reactome) + GSEA]
  │
  ▼
[Validation vs MAQC qPCR + Quarto DE Report]
```

---

## Analytical Validation

*Will be populated upon completion of Phase 3.*

| Dataset | Comparison | Truth | Metric | Result |
| :--- | :--- | :--- | :--- | :---: |
| **SEQC2 / MAQC** | UHRR vs. HBRR | MAQC TaqMan qPCR fold changes | Spearman ρ of log2FC | *TBD* |
| **SEQC2 / MAQC** | UHRR vs. HBRR | MAQC TaqMan qPCR | DE call AUC | *TBD* |
| **airway** (Himes 2014) | Dexamethasone vs. control | Known responders (*DUSP1*, *FKBP5*, *PER1*, *KLF15*) | Recovered at FDR < 0.05 | *TBD* |

---

## Project Roadmap & TODOs

### Phase 0: Environment
- [ ] `pixi.toml` + `pixi.lock`: `default` (Snakemake, fastp, STAR, Salmon, MultiQC, RSeQC), `r` (R 4.3+, DESeq2, apeglm, tximport, clusterProfiler, ComplexHeatmap, Quarto).
- [ ] Reuse `align_qc` and reporting rules from the shared `modules` repository.

### Phase 1: Data & References
- [ ] GENCODE GRCh38 genome + annotation; Salmon decoy-aware index.
- [ ] Download `airway` FASTQs (GEO GSE52778) and SEQC2/MAQC UHRR/HBRR replicates.
- [ ] *Test profile:* subsample reads to a few chromosomes for CI.

### Phase 2: Core Pipeline
- [ ] **`qc.smk`**, **`align.smk`**, **`quant.smk`** rules.
- [ ] **`de.smk`:** DESeq2 driven by `config/design.yaml` (formula, contrasts, reference levels).
- [ ] **`enrich.smk`:** ORA with expressed-gene background + GSEA on shrunken LFC.

### Phase 3: Validation & Reporting
- [ ] `workflow/scripts/maqc_concordance.R`: map MAQC qPCR assays to genes, compare log2FC.
- [ ] Quarto report: QC summary, PCA, volcano/MA plots, top genes, enrichment dot plots, validation section.

---

## Repository Structure

```text
pathway-de-smk/
├── pixi.toml / pixi.lock
├── config/          (config.yaml, config_test.yaml, samples.tsv, design.yaml)
├── workflow/
│   ├── Snakefile
│   ├── rules/       (qc, align, quant, de, enrich, report)
│   └── scripts/     (deseq2.R, enrich.R, maqc_concordance.R, report.qmd)
└── README.md
```

---

## Quick Start (Target Interface)

```bash
git clone https://github.com/nesirli/pathway-de-smk.git
cd pathway-de-smk
pixi install --all
pixi run dry-run
pixi run test
```

---

## Disclaimer
Built for bioinformatics learning, portfolio demonstration and research benchmarking with public reference data.
