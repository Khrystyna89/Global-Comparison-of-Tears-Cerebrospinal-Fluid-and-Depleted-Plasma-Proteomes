# Global Comparison of Tears, Cerebrospinal Fluid and Depleted Plasma Proteomes

**Author:** Khrystyna Malysheva

**Course:** Introduction to Proteomic Data Analysis

---

## Project Overview

This repository contains a bioinformatics workflow for large-scale comparative proteomic analysis of three human biological fluids:

* Tear fluid (Tears DIA)
* Cerebrospinal fluid (CSF DIA)
* Depleted plasma (DIA)

The project focuses on evaluating proteome coverage, protein overlap, abundance patterns, sample similarity, and protein stability across biological fluids with different physiological roles and accessibility.

---

## Data Availability

Some datasets used in this project are private and therefore are not included in this repository.

The source code is provided to demonstrate the complete analytical workflow, data processing strategy, statistical analyses, and visualization procedures.

---

## Biological Background

Different biological fluids provide complementary information about physiological and pathological processes.

* Tear fluid represents a non-invasive source of biological material.
* Cerebrospinal fluid (CSF) reflects processes occurring within the central nervous system.
* Depleted plasma provides a systemic overview of organism-wide biological activity.

Comparing these proteomes can help identify shared molecular signatures, fluid-specific proteins, and potential biomarker candidates.

---

## Objectives

The main objectives of this project were to:

* Compare proteome coverage across biological fluids
* Identify shared and fluid-specific proteins
* Evaluate protein detection frequency
* Assess abundance distributions
* Compare sample-to-sample similarity
* Investigate dynamic range characteristics
* Identify stable proteins consistently detected across fluids

---

# Workflow

## 1. Protein Coverage Analysis

Protein counts were calculated for each dataset to evaluate overall proteome coverage.

![Protein Coverage](output/01_protein_coverage_barplot.png)

The analysis revealed substantial differences in proteome coverage among the investigated biofluids.

---

## 2. Mean Abundance vs Detection Frequency

For each protein:

* Mean abundance was calculated
* Detection frequency across samples was determined

![Mean Abundance vs Detection Frequency](output/02_mean_abundance_vs_detection_count.png)

Proteins with higher abundance tended to be detected more consistently across samples.

---

## 3. Protein Intersection Analysis

Protein overlap between tears, CSF and depleted plasma was evaluated using intersection analysis.

![Protein Intersections](output/03_upset_like_intersections.png)

This analysis identified proteins unique to individual fluids as well as proteins shared between multiple biological compartments.

---

## 4. Sample Correlation Analysis

Pearson correlation coefficients were calculated between all samples to assess proteomic similarity.

![Sample Correlation Heatmap](output/04_sample_correlation_heatmap.png)

The correlation heatmap revealed clustering patterns associated with biological fluid type.

---

## 5. Shared Protein Expression Patterns

Proteins detected across all three biofluids were visualized using hierarchical clustering.

![Shared Proteins Heatmap](output/05_shared_proteins_heatmap_top_variable.png)

Shared proteins exhibited both conserved and fluid-specific abundance profiles.

---

## 6. Rank-Abundance Analysis

Rank-abundance curves were generated to compare proteome complexity and dynamic range.

![Rank Abundance Curves](output/06_rank_abundance_curves.png)

The curves illustrate differences in abundance distributions and proteomic dynamic range among biological fluids.

---

## Main Outputs

The workflow automatically generates:

* Protein coverage summaries
* Detection frequency statistics
* Intersection analyses
* Correlation heatmaps
* Shared protein heatmaps
* Rank-abundance curves
* Dynamic range summaries
* Lists of shared and fluid-specific proteins
* Excel reports containing key results

---

## Repository Structure

```text
Project4_Global_Comparison/
│
├── README.md
│
├── script/
│   ├── 01_Data_Processing_and_Quality_Control.R
│   └── project4_global_comparison_R_code.R
│
└── output/
    ├── 01_protein_coverage_barplot.png
    ├── 02_mean_abundance_vs_detection_count.png
    ├── 03_upset_like_intersections.png
    ├── 04_sample_correlation_heatmap.png
    ├── 05_shared_proteins_heatmap_top_variable.png
    └── 06_rank_abundance_curves.png
```

---

## Software and Packages

The analyses were performed in R using:

* tidyverse
* data.table
* pheatmap
* ComplexUpset
* openxlsx

---

## Conclusion

This workflow provides a comprehensive comparison of proteomic profiles across tears, cerebrospinal fluid and depleted plasma. By integrating protein coverage analysis, intersection analysis, abundance profiling, correlation assessment and stability metrics, the project offers a robust framework for evaluating biological fluid proteomes and identifying candidate proteins for future biomarker-oriented and translational research.
