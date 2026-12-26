
# Metabolic Engineering

A collection of computational and research-based projects undertaken as part of **BT4413 – Metabolic Engineering** at the Indian Institute of Technology Guwahati.

The projects explore the application of genome-scale metabolic modelling, mathematical optimization, gene knockout strategies and comparative genomics to understand and improve the production of industrially important metabolites in *Escherichia coli*.

---

## Project 1: In-Silico Metabolic Engineering of E. coli for L-Valine Overproduction

[View Project Folder](./L-Valine-Overproduction) | [Read Project Report](./L-Valine-Overproduction/L_Valine_Project_Report.pdf)

### Objective

To investigate metabolic engineering strategies for enhanced L-valine production in *E. coli* using the iJR904 genome-scale metabolic model, while maintaining a minimum cellular growth rate.

The analysis aimed to identify gene knockout combinations satisfying the following constraints:

- Minimum growth rate: 0.35 h⁻¹
- Minimum L-valine secretion: 0.17 mmol/gDW/h

### Computational Framework

| Component | Specification |
|---|---|
| Organism | Escherichia coli K-12 |
| Metabolic Model | iJR904 |
| Reactions | 1,075 |
| Metabolites | 761 |
| Genes | 904 |
| Optimization Methods | FBA and Linear MOMA |
| Programming Languages | Python and MATLAB |
| Modelling Library | COBRApy |
| Optimization Solver | GLPK |

### Methodology

1. Established the wild-type metabolic baseline using Flux Balance Analysis (FBA).
2. Evaluated the effects of individual gene knockouts on cellular growth and L-valine secretion.
3. Applied linear Minimization of Metabolic Adjustment (MOMA) to predict mutant metabolic flux distributions.
4. Screened all 21 double-gene knockout combinations among seven selected genes: `aceE`, `aceF`, `lpd`, `pfkA`, `pfkB`, `mdh` and `tpiA`.
5. Evaluated metabolic pathway fluxes, nutrient uptake and target feasibility.
6. Compared production–growth trade-offs between the wild-type strain and the selected double knockout.

### Key Results

The `lpd + tpiA` double-gene knockout demonstrated the highest predicted L-valine secretion among the 21 tested linear MOMA solutions.

| Simulation | Growth Rate (h⁻¹) | Valine Secretion (mmol/gDW/h) |
|---|---:|---:|
| Wild-Type Biomass-Maximizing FBA | 0.921948 | 0.000000 |
| lpd + tpiA — Linear MOMA | 0.456436 | 1.004144 |
| Wild-Type Valine-Maximizing FBA | 0.350000 | 6.361482 |
| lpd + tpiA — Valine-Maximizing FBA | 0.350000 | 6.066307 |

The selected double knockout satisfied both assignment thresholds and achieved approximately 5.91 times the minimum target valine secretion in the linear MOMA solution.

However, the knockout did not increase the theoretical maximum valine production predicted by FBA compared with the wild type. This highlights the distinction between predicting a mutant's metabolic response and maximizing its theoretical production capacity.

All results represent in-silico predictions and require experimental validation.

### Results and Visualizations

#### Growth–Production Trade-off Using Linear MOMA

![MOMA Growth Production](./L-Valine-Overproduction/figures/MOMA_Growth_Production.png)

#### FBA Production–Growth Trade-off

![FBA Production Growth](./L-Valine-Overproduction/figures/FBA_Production_Growth.png)

[View All Figures](./L-Valine-Overproduction/figures)

### Source Code

| File | Description |
|---|---|
| [complete_analysis.py](./L-Valine-Overproduction/code/complete_analysis.py) | FBA, linear MOMA, gene knockout simulations and CSV result generation |
| [run_analysis.m](./L-Valine-Overproduction/code/run_analysis.m) | MATLAB orchestration of the Python computational workflow |
| [plot_results.m](./L-Valine-Overproduction/code/plot_results.m) | MATLAB visualization of simulation results |

[View Source Code Folder](./L-Valine-Overproduction/code)

### Dataset

- [Reaction Reference Workbook](./L-Valine-Overproduction/data/All%20reactions.xls)
- [iJR904 Genome-Scale Metabolic Model — BiGG Database](https://biggdata.ucsd.edu/models/iJR904)

The reaction workbook is a reference dataset supplied for the assignment. The complete iJR904 SBML model must be obtained separately for running the simulations.

### Computational Results

| File | Description |
|---|---|
| [Wild-Type FBA](./L-Valine-Overproduction/results/wild_type_FBA.csv) | Baseline metabolic performance |
| [Single Knockout Growth](./L-Valine-Overproduction/results/single_knockout_growth.csv) | Growth rates following individual gene deletions |
| [Single Knockout FBA](./L-Valine-Overproduction/results/single_knockout_FBA_valine.csv) | Maximum valine production following single deletions |
| [Single Knockout MOMA](./L-Valine-Overproduction/results/single_knockout_MOMA.csv) | Predicted metabolic responses to individual knockouts |
| [Double Knockout MOMA](./L-Valine-Overproduction/results/double_knockout_MOMA.csv) | Screening results for all 21 double-knockout combinations |
| [Maximum Valine FBA](./L-Valine-Overproduction/results/maximum_valine_FBA.csv) | Comparison of theoretical valine production capacities |
| [Target Feasibility](./L-Valine-Overproduction/results/target_feasibility.csv) | Evaluation against the specified growth and secretion targets |
| [Complete Simulation Log](./L-Valine-Overproduction/results/final_results.txt) | Original numerical simulation outputs |

[View All Simulation Results](./L-Valine-Overproduction/results)

---

## Project 2: Metabolic Engineering of E. coli for Enhanced Succinic Acid Production

[View Project Folder](./Succinic-Acid-Production) | [View Presentation](./Succinic-Acid-Production/Succinic_Acid_Presentation.pdf.pdf)

### Objective

To study how comparative genome analysis and in-silico gene knockout simulations can guide the metabolic engineering of *Escherichia coli* for enhanced succinic acid production.

This project involved a detailed review and scientific presentation of a published research study by Lee et al. (2005).

### Research Overview

The study compared the metabolic characteristics of mixed-acid-fermenting *E. coli* with the naturally succinic-acid-producing bacterium *Mannheimia succiniciproducens*.

The analysis explored:

- Comparative genomic identification of metabolic engineering targets.
- Redistribution of carbon flux through central metabolic pathways.
- Simulation-guided selection of gene knockout combinations.
- Flux Balance Analysis for predicting metabolic performance.
- Experimental validation of computational predictions reported in the original study.
- Quantification of fermentation products using High-Performance Liquid Chromatography (HPLC).

### Findings Discussed

The published study identified the combined disruption of `ptsG`, `pykF` and `pykA` as an effective strategy for redirecting metabolic flux towards succinic acid production.

The engineered strain demonstrated a greater than sevenfold increase in succinic acid production, as reported by the original researchers.

The presentation examines how comparative genomics, computational optimization and experimental validation can collectively support rational metabolic engineering.

This project is a research-paper analysis, rather than an independently conducted laboratory experiment.

### Reference

Lee, S. J., Lee, D. Y., Kim, T. Y., Kim, B. H., Lee, J., & Lee, S. Y. (2005).

*Metabolic Engineering of Escherichia coli for Enhanced Production of Succinic Acid, Based on Genome Comparison and In Silico Gene Knockout Simulation.*

Applied and Environmental Microbiology, 71(12), 7880–7887.

- [Original Research Paper](https://doi.org/10.1128/AEM.71.12.7880-7887.2005)
- [Project Presentation](./Succinic-Acid-Production/Succinic_Acid_Presentation.pdf.pdf)

---

## Skills and Technologies

- Python
- MATLAB
- COBRApy
- GLPK
- Computational Biology
- Systems Biology
- Bioinformatics
- Genome-Scale Metabolic Modelling
- Linear Programming
- Constraint-Based Optimization
- Flux Balance Analysis
- Minimization of Metabolic Adjustment
- Comparative Genomics
- Scientific Data Visualization

---

## Author

**Kritika Shree**

Department of Biosciences and Bioengineering  
Indian Institute of Technology Guwahati

BT4413 – Metabolic Engineering | 2026

---

## Acknowledgements

The projects were undertaken as part of the Metabolic Engineering course at IIT Guwahati. The iJR904 model, associated reaction data and published research retain their respective attribution and ownership.
