# hts-drug-screening-analysis

**HTS compound screening pipeline for proximity-based drug discovery (PROTACs, molecular glues)**

[![CI](https://github.com/shipatel302/hts-drug-screening-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/shipatel302/hts-drug-screening-analysis/actions)
![R](https://img.shields.io/badge/R-≥4.2-276DC3?logo=r)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

An R-based pipeline for processing high-throughput screening (HTS) data — plate QC (Z' factor, SSMD), 4-parameter log-logistic dose-response curve fitting, IC50 estimation with 95% CI, hit identification, and downstream integration with transcriptomic and proteomic data for multi-omics candidate prioritization.

---

## Pipeline Overview

```
Plate QC (Z' factor / SSMD)
    → 4PL Dose-Response Fitting (drc)
    → IC50 Estimation with 95% CI
    → Hit Identification (Tier 1/2/3)
    → DESeq2 Transcriptomic Integration
    → LFQ Proteomic Integration
    → Composite Prioritization Score
    → Ranked Candidate List
```

---

## Background

**Proximity-based drug modalities** — PROTACs and molecular glues — induce targeted protein degradation by hijacking the ubiquitin-proteasome system. Unlike traditional occupancy-driven inhibitors, they require event-driven pharmacology assessments: the dose-response relationship is often **non-monotonic (hook effect)**, IC50 values need **confidence intervals** to be meaningful, and hit prioritization must integrate **transcriptomic and proteomic evidence** of target degradation.

This pipeline is purpose-built for that context.

---

## Module Summary

| Module | File | Key Functions |
|--------|------|---------------|
| Plate QC | `R/plate_qc.R` | `compute_z_prime()`, `compute_ssmd()`, `run_plate_qc()` |
| Dose-Response | `R/dose_response.R` | `fit_4pl()`, `run_dose_response()`, `plot_dr_curve()` |
| Hit ID | `R/hit_identification.R` | `identify_hits()` |
| Omics Integration | `R/omics_integration.R` | `run_deseq2()`, `run_lfq_analysis()`, `map_hits_to_omics()` |
| Prioritization | `R/prioritization.R` | `prioritize_candidates()` |
| Utilities | `R/utils.R` | `check_packages()`, `minmax()` |

---

## Quick Start

### 1. Clone

```bash
git clone https://github.com/shipatel302/hts-drug-screening-analysis.git
cd hts-drug-screening-analysis
```

### 2. Install dependencies

```r
# In R or RStudio
source("R/utils.R")
check_packages()
```

### 3. Run demo (no data needed)

```bash
Rscript scripts/run_demo.R
```

Generates fully simulated PROTAC/molecular glue screening data and runs the complete pipeline.

### 4. Run on real data

Edit `config/config.yaml` to point to your data:

```yaml
data:
  screening_dir:   "data/screening"      # one CSV per plate
  rnaseq_dir:      "data/rnaseq"         # counts_matrix.tsv
  proteomics_dir:  "data/proteomics"     # MaxQuant proteinGroups.txt
  metadata:        "data/metadata.tsv"
```

Then run:

```bash
Rscript run_pipeline.R --config config/config.yaml --outdir results/
```

Run specific steps only:

```bash
Rscript run_pipeline.R --steps qc,dose_response,hits
```

---

## Repository Structure

```
hts-drug-screening-analysis/
├── run_pipeline.R              # Main entry point
├── DESCRIPTION                 # R package metadata + dependencies
├── config/
│   └── config.yaml             # All parameters
├── R/
│   ├── plate_qc.R              # Z' factor, SSMD, CV, outlier flagging
│   ├── dose_response.R         # 4PL fitting (drc), IC50 + 95% CI
│   ├── hit_identification.R    # Hit tiering + scatter plots
│   ├── omics_integration.R     # DESeq2 + LFQ proteomics
│   ├── prioritization.R        # Composite score + heatmap
│   ├── reporting.R             # HTML report
│   └── utils.R                 # Shared utilities
├── scripts/
│   └── run_demo.R              # Demo run (simulated data)
├── data/example/               # Example input file formats
└── .github/workflows/ci.yml    # CI: lint + demo run
```

---

## Input Formats

### Plate CSV (`data/screening/PLATE_01.csv`)

```
well,row,col,signal,well_type,concentration_uM,compound_id
A01,A,1,98234,DMSO,0,CTRL
A02,A,2,1243,Staurosporine,10,CTRL
B01,B,1,45123,compound,0.001,PROTAC_001
...
```

### Count matrix (`data/rnaseq/counts_matrix.tsv`)

Standard gene × sample integer count matrix (featureCounts output).

### Proteomics (`data/proteomics/proteinGroups.txt`)

MaxQuant `proteinGroups.txt` with LFQ intensity columns.

---

## Outputs

```
results/
├── qc/
│   ├── plate_qc_summary.tsv       # Z', SSMD, CV per plate
│   ├── z_prime_barplot.pdf
│   └── ssmd_barplot.pdf
├── dose_response/
│   ├── dose_response_summary.tsv  # IC50, CI, Hill slope, R² per compound
│   ├── ic50_distribution.pdf
│   └── curves/                    # Per-compound 4PL curve PDFs
├── hits/
│   ├── hits_table.tsv             # All hits with tier classification
│   ├── hit_tier_summary.tsv
│   ├── hit_scatter.pdf            # IC50 vs Efficacy
│   └── hit_tier_barplot.pdf
├── integration/
│   ├── deseq2/deseq2_results.tsv
│   ├── deseq2/volcano.pdf
│   ├── lfq/lfq_results.tsv
│   └── hits_omics_overlap.tsv
└── prioritization/
    ├── ranked_candidates.tsv      # Final ranked list with composite scores
    ├── ranked_candidates_lollipop.pdf
    └── score_heatmap.pdf
```

---

## Plate QC Metrics

| Metric | Formula | Threshold |
|--------|---------|-----------|
| **Z' factor** | `1 - (3σ_pos + 3σ_neg) / \|μ_pos - μ_neg\|` | ≥ 0.5 |
| **SSMD** | `(μ_pos - μ_neg) / √(σ²_pos + σ²_neg)` | \|SSMD\| ≥ 3 |
| **CV** | `σ / μ × 100` | ≤ 15% |

*References: Zhang et al. (1999) J Biomol Screen; Zhang XD (2007) J Biomol Screen*

---

## Dose-Response Model

The **4-parameter log-logistic model** (Hill equation):

```
f(x) = Lower + (Upper - Lower) / (1 + (x / IC50)^Hill)
```

- `Hill` — slope steepness  
- `Lower` — minimum response (baseline)  
- `Upper` — maximum response (efficacy ceiling)  
- `IC50` — concentration at 50% effect  

Fitted using `drc::drm()` with robust median regression and `apeglm`-shrunk IC50 confidence intervals.

---

## Prioritization Score

```
Composite Score = w₁·Potency + w₂·Efficacy + w₃·CurveQuality
                + w₄·DEG_Overlap + w₅·Protein_Overlap
```

Default weights configurable in `config/config.yaml`.

---

## Author

**Shivani Patel**  
M.S. Bioinformatics Data Science, University of Delaware  
[linkedin.com/in/shivanip99](https://linkedin.com/in/shivanip99) · [github.com/shipatel302](https://github.com/shipatel302)

---

## License

MIT
