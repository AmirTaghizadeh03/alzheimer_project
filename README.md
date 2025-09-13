# Alzheimer Differential Expression Analysis

This project analyzes gene expression data related to Alzheimer’s disease using publicly available GEO datasets (GSE5281).  
The pipeline processes raw data, performs differential expression analysis, and generates results and plots.

---

## Project Structure

alzheimer_project/
│
├── data/
│ ├── raw/ # Raw GEO data files
│ ├── processed/ # Processed metadata and DE results
│
├── figures/ # Plots (volcano, heatmap, etc.)
├── results/ # Final differential expression outputs
├── scripts/ # Analysis pipeline scripts
└── README.md

---

## Pipeline Steps

1. **Load Data**  
   Import raw gene expression data (`GSE5281_series_matrix.txt`).

2. **Preprocessing**  
   Clean, normalize, and prepare data for downstream analysis.

3. **Metadata Extraction**  
   Assign samples to Alzheimer vs. Control groups.

4. **Differential Expression Analysis (DEA)**  
   Perform statistical testing to identify differentially expressed genes (DEGs).

5. **Visualization**  
   Generate:
   - Volcano plot  
   - Heatmap of top DEGs  
   - PCA plot

6. **Results Export**  
   Save DEG tables to `/processed/` and `/results/`.

---

## Example Output

- `processed/GSE5281_DE_results.csv` → DEG table with log2FC and p-values  
- `figures/volcano_plot.png` → Volcano plot  
- `figures/heatmap_top_genes.png` → Heatmap  
- `results/DE_summary.csv` → Summary DEG statistics  

---

## Requirements

- Python 3.9+
- Packages:
  - pandas  
  - numpy  
  - matplotlib  
  - seaborn  
  - scipy  
  - scikit-learn  

Install with:  
```bash
pip install -r requirements.txt
