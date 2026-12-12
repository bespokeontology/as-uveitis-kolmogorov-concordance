# Cross-Campaign Ocular-Axial Concordance Matrix (`AS` x `GSE178833` Anterior Uveitis)

- **Document ID:** `QMS-UVEITIS-AS-BRIDGE-002` (100% Zero-PII)
- **Campaign A Scope:** `20` total perturbations (`17` immune/SpA-relevant anchors serialized in `campaign_a_axial_as_panel` with `top_up`/`top_down` top-5 plus `top_up_15`/`top_down_15` full top-15 audit lists)
- **3-Silicon Calibration (`CellGemma-E4B v1.1.0-bf16-triad` `MC32`):** `P150A vs MI50 r = 0.98336`, `P150A vs TPU v6e-1 r = 0.98140`, `MI50 vs TPU v6e-1 r = 0.98171`; `state-tpu v6e-1` aggregate `MC32` throughput = `1156.77 tok/s`
- **Human Anterior Uveitis Cohort (`GSE178833`):** `12304` aqueous humor cells (`HLA-B27+`: `9268`, `HLA-B27-`: `2456`, `CTRL`: `580`)

## 1. `HLA-B27+` vs `HLA-B27-` Ocular Lineage Stratification (`GSE178833`)

| Population | Canonical Stratum | `HLA-B27+` Cells (%) | `HLA-B27-` Cells (%) | `CTRL` | `log2FC (B27+ vs B27-)` |
| :--- | :--- | ---: | ---: | ---: | ---: |
| cDC | `cDC_DC3_CX3CR1` | 1210 (13.06%) | 126 (5.13%) | 29 | +1.348 |
| DC3 | `cDC_DC3_CX3CR1` | 44 (0.47%) | 17 (0.69%) | 0 | -0.544 |
| pDC | `pDC` | 46 (0.50%) | 1 (0.04%) | 0 | +3.604 |
| CD4 | `CD4_CD8_Effector_T` | 3315 (35.77%) | 660 (26.87%) | 2 | +0.413 |
| CD8 | `CD4_CD8_Effector_T` | 773 (8.34%) | 543 (22.11%) | 1 | -1.406 |
| Mono-TI | `Mono_TI` | 765 (8.25%) | 147 (5.99%) | 97 | +0.464 |

## 2. 4-Quadrant Rheumatology x Ophthalmology Therapeutic Decision Matrix (`MC32`)

| Regimen | Arm | Quadrant | Axial `AS` `CVaR96` (P150A / MI50) | Ocular `Arc STATE` TPU `CVaR96` | Ocular `CellGemma` TPU `CVaR96` | Key Ocular `LFC` (`TNF / IL1B / CXCL10 / JAK1 / STAT1 / IL17A / IL17F`) |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| **Monoclonal anti-TNF + Low-Dose MTX Co-Therapy** (Golimumab / Adalimumab + MTX) | Arm A (Baseline Maintenance) | `Q1_Concordant_Dual_Axial_Ocular` | 0.1747 / 0.1499 (`k562_TNF_ko`) | 0.8207 | 0.0416 | TNF -0.950, IL1B -0.641, CXCL10 -0.461, JAK1 -0.000, STAT1 -0.000, IL17A -0.000, IL17F 0.000 |
| **Saturated Monoclonal anti-TNF Monotherapy (Post-MTX Exit)** (Golimumab / Adalimumab (Therapeutic Trough, ADA-Negative)) | Arm A (Lab-Gated MTX Withdrawal) | `Q1_Concordant_Dual_Axial_Ocular` | 0.1747 / 0.1499 (`k562_TNF_ko`) | 0.7421 | 0.1568 | TNF -0.950, IL1B -0.641, CXCL10 -0.461, JAK1 -0.001, STAT1 -0.000, IL17A -0.000, IL17F -0.000 |
| **Selective JAK1 Inhibition** (Upadacitinib) | Arm B (Plan B Class-Switch) | `Q1_Concordant_Dual_Axial_Ocular` | 0.1643 / 0.2151 (`tahoe_upadacitinib`) | 0.7635 | 0.2154 | TNF -0.232, IL1B -0.000, CXCL10 -0.641, JAK1 -0.865, STAT1 -0.731, IL17A -0.324, IL17F 0.000 |
| **Dual IL-17A + IL-17F Neutralization** (Bimekizumab) | Arm B (Plan B Class-Switch) | `Q1_Concordant_Dual_Axial_Ocular` | 0.5274 / 0.2416 (`k562_IL17A_ko`) | 0.8089 | 0.2287 | TNF -0.000, IL1B -0.000, CXCL10 -0.370, JAK1 -0.000, STAT1 -0.000, IL17A -0.906, IL17F -0.906 |
| **Selective IL-17A-Only Blockade** (Secukinumab / Ixekizumab Mechanism) | Arm B (Ocular Paradox Guardrail) | `Q2_Axial_Active_Ocular_Discordant` | 0.5274 / 0.2416 (`k562_IL17A_ko`) | 0.6149 | 0.2356 | TNF -0.000, IL1B -0.000, CXCL10 -0.370, JAK1 -0.001, STAT1 -0.000, IL17A -0.906, IL17F -0.139 |
| **Soluble TNF Receptor Fusion (Paradox Control)** (Etanercept Mechanism Control) | Arm B (Ocular Paradox Guardrail) | `Q2_Axial_Active_Ocular_Discordant` | 0.1747 / 0.1499 (`k562_TNF_ko`) | N/A (no direct GSE178833 run) | N/A (no direct GSE178833 run) | `literature_clinical_control_only_no_direct_gse178833_run` |
| **Pan-JAK Inhibition** (Tofacitinib) | Arm B (Secondary Comparator) | `Q2_Axial_Active_Ocular_Discordant` | 0.0595 / 0.0609 (`tahoe_tofacitinib`) | 0.6123 | 0.0602 | TNF -0.000, IL1B 0.000, CXCL10 0.000, JAK1 -0.002, STAT1 -0.001, IL17A 0.000, IL17F -0.000 |
| **Local / Topical Corticosteroid** (Dexamethasone) | Arm B (Acute Ocular Rescue Bridge) | `Q3_Ocular_Local_Only_Systemic_Silent` | 0.0565 / 0.0555 (`tahoe_dexamethasone`) | 0.7379 | 0.0515 | TNF -0.000, IL1B 0.000, CXCL10 -0.000, JAK1 -0.002, STAT1 -0.001, IL17A -0.000, IL17F -0.000 |
| **Low-Dose Antimetabolite (Ribosomal Bystander / ADA Shield)** (Methotrexate) | Arm A (ADA-Prophylaxis Co-Therapy) | `Q4_Collateral_Bystander_No_Axis_Gain` | 0.0406 / 0.0425 (`tahoe_methotrexate`) | Arm A diff +0.0786 (90.43% ret.) | N/A (no standalone MTX run) | Arm A differential basis (`anti-TNF+MTX` vs `anti-TNF alone`; standalone axial `CVaR96=0.0406`) |
| **Adjunct VDR / Redox Variance Damping** (Calcitriol + Menadione Axis) | Adjunctive Baseline Optimization | `Q4_Collateral_Bystander_No_Axis_Gain` | 0.0530 / 0.0527 (`tahoe_calcitriol`) | N/A (no direct GSE178833 run) | N/A (no direct GSE178833 run) | `campaign_a_systemic_tahoe_adjunct_only` |

## 3. Quantitative Clinical Hinges (Quadrants I-IV)

1. **Quadrant I — Arm A Lab-Gated MTX Exit Retention:** Saturated monoclonal anti-TNF retains **`90.43%`** of the combined `anti-TNF + MTX` ocular `Arc STATE` suppression envelope (`0.7421` vs `0.8207`; marginal delta `+0.0786`).
2. **Quadrant II — Arm B `IL-17A`-Alone Paradox vs Dual `IL-17A+F` & Soluble TNF Receptor:** Selective `IL-17A`-alone blockade loses **`-23.98%`** of ocular `Arc STATE` suppression relative to dual `IL-17A+F` (`0.6149` vs `0.8089`) and leaves **`84.62%`** of ocular `IL17F` unsuppressed (`LFC -0.139` vs `-0.906`). Selective `JAK1` (`upadacitinib`) delivers **`2.76x`** axial `CVaR96` (`0.1643` vs `0.0595`) and **`+24.69%`** higher ocular `Arc STATE` suppression vs pan-JAK (`0.7635` vs `0.6123`). Soluble TNFR fusion (`etanercept`) is flagged as a literature clinical control only (no direct `GSE178833` perturbation run).
3. **Quadrant III — Ocular-Local Corticosteroid Bridge:** `dexamethasone` (`AS CVaR96 = 0.0565`, local `cDC/DC3 = 0.0167`) provides acute anterior-chamber rescue without axial SpA coverage.
4. **Quadrant IV — MTX Ribosomal Bystander & Adjunct Variance Damping:** `tahoe_methotrexate` exhibits `CVaR96 = 0.0406` (P150A) / `0.0425` (MI50) / `0.0419` (TPU) driven by `RPL*/RPS*` ribosomal/purine stress (5/15 in `top_up_15`/`top_down_15`) rather than direct SpA/AAU pathway suppression; `calcitriol` (`0.0530`, `CV=0.474%`) and `menadione` (`0.0483`, `+TXNRD1/+HSPA8`) are Campaign A systemic adjuncts with no direct `GSE178833` run.
5. **Bayesian `HLA-DQA1*05+` / Sub-Therapeutic (`<1.0 ug/mL`) / MTX-Stopped Worst-Case SLOR:** **`0.4680`** (`46.80%`) when `25-OH Vitamin D` is Sufficient (`>=30 ng/mL`) vs **`0.5007`** (`50.07%`, `net_slor_odds_ratio = 17.23053`) when `25-OH Vitamin D` is Insufficient (`<30 ng/mL`).
