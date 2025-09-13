import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
import matplotlib.pyplot as plt
import seaborn as sns
import os

# -------------------------------
# Paths
# -------------------------------
raw_file = r"C:\Users\Asus\Desktop\alzheimer_project\data\raw\GSE5281_series_matrix.txt"
processed_dir = r"C:\Users\Asus\Desktop\alzheimer_project\data\processed"
figures_dir = r"C:\Users\Asus\Desktop\alzheimer_project\figures"
results_dir = r"C:\Users\Asus\Desktop\alzheimer_project\results"

# Create directories if they do not exist
os.makedirs(processed_dir, exist_ok=True)
os.makedirs(figures_dir, exist_ok=True)
os.makedirs(results_dir, exist_ok=True)

# -------------------------------
# Step 1: Load expression matrix
# -------------------------------
expr = pd.read_csv(raw_file, sep='\t', comment='!', index_col=0)
expr = expr.apply(pd.to_numeric, errors='coerce')
print("Full matrix shape:", expr.shape)

# -------------------------------
# Step 2: Subset samples (lightweight)
# -------------------------------
# 5 AD and 5 Control samples based on metadata
ad_samples = expr.columns[:5]       # first 5 samples = AD (example)
control_samples = expr.columns[5:10] # next 5 samples = Control
subset_samples = list(ad_samples) + list(control_samples)
expr_sub = expr[subset_samples]

# -------------------------------
# Step 3: Keep top 1000 variable genes
# -------------------------------
top_genes = expr_sub.var(axis=1).sort_values(ascending=False).head(1000).index
expr_sub = expr_sub.loc[top_genes]
print("Subset expression shape:", expr_sub.shape)

# -------------------------------
# Step 4: DE analysis vectorized
# -------------------------------
ad_matrix = expr_sub[ad_samples]
control_matrix = expr_sub[control_samples]

log2fc = ad_matrix.mean(axis=1) - control_matrix.mean(axis=1)
t_stats, p_values = ttest_ind(ad_matrix.T, control_matrix.T, equal_var=False, nan_policy='omit')

de_results = pd.DataFrame({
    'Probe': expr_sub.index,
    'log2FC': log2fc,
    'p_value': p_values
}).sort_values('p_value')

# Save DE results in processed folder
de_results_path_proc = os.path.join(processed_dir, "DE_results_subset.csv")
de_results.to_csv(de_results_path_proc, index=False)
print("DE results saved at:", de_results_path_proc)

# -------------------------------
# Step 5: Volcano plot
# -------------------------------
plt.figure(figsize=(10,8))
sns.scatterplot(
    x=de_results['log2FC'],
    y=-np.log10(de_results['p_value']),
    hue=((de_results['p_value'] < 0.05) & (abs(de_results['log2FC']) > 1)),
    palette={True:'red', False:'grey'},
    legend=False,
    s=40
)
plt.axhline(-np.log10(0.05), color='blue', linestyle='--')
plt.axvline(1, color='green', linestyle='--')
plt.axvline(-1, color='green', linestyle='--')
plt.xlabel("log2 Fold Change")
plt.ylabel("-log10(p-value)")
plt.title("Volcano Plot: AD vs Control - Subset")
volcano_path = os.path.join(figures_dir, "volcano_plot_subset.png")
plt.savefig(volcano_path, dpi=300, bbox_inches='tight')
plt.show()
print("Volcano plot saved at:", volcano_path)

# -------------------------------
# Step 6: Heatmap top 50 DEGs (Fixed)
# -------------------------------
top50_genes = de_results.head(50)['Probe']
data = expr_sub.loc[top50_genes]

g = sns.clustermap(
    data,
    cmap='vlag',
    standard_scale=1,
    figsize=(12,10),
    yticklabels=True,
    xticklabels=True,
    dendrogram_ratio=(.1, .2),
    cbar_pos=(0.02, 0.8, 0.05, 0.18)
)
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right', fontsize=10)
plt.setp(g.ax_heatmap.get_yticklabels(), fontsize=10)
heatmap_path = os.path.join(figures_dir, "heatmap_top50_subset_fixed.png")
plt.savefig(heatmap_path, dpi=300, bbox_inches='tight')
plt.show()
print("Fixed Heatmap saved at:", heatmap_path)

# -------------------------------
# Step 7: Save results in results folder
# -------------------------------
# Full DE results
de_results_path_res = os.path.join(results_dir, "DE_results_subset.csv")
de_results.to_csv(de_results_path_res, index=False)

# Top 20 DEGs
top20_degs = de_results.head(20)
top20_path = os.path.join(results_dir, "top20_DEGs.csv")
top20_degs.to_csv(top20_path, index=False)

# Summary
num_sig_genes = ((de_results['p_value'] < 0.05) & (abs(de_results['log2FC']) > 1)).sum()
summary_path = os.path.join(results_dir, "summary.txt")
with open(summary_path, 'w') as f:
    f.write(f"Total DE genes (p<0.05 & |log2FC|>1): {num_sig_genes}\n")
    f.write("Top 20 DEGs saved in top20_DEGs.csv\n")
    f.write("Full DE results saved in DE_results_subset.csv\n")

print("Results saved in:", results_dir)
