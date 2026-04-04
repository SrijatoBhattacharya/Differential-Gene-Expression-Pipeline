import pandas as pd
import scipy.stats as stats
import statsmodels.stats.multitest as mt
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

file_path = "METABRIC_RNA_Mutation.csv"

print("Loading genomic matrix... this might take a second.")
df = pd.read_csv(file_path)


print("Segmenting cohorts based on ER Status...")

er_positive_patients = df[df['er_status'] == 'Positive']
er_negative_patients = df[df['er_status'] == 'Negative']

print(f"ER+ Cohort Size: {len(er_positive_patients)} patients")
print(f"ER- Cohort Size: {len(er_negative_patients)} patients")

genes_only_positive = er_positive_patients.iloc[:, 31:]
genes_only_negative = er_negative_patients.iloc[:, 31:]

print("Cleaning dirty data: Forcing matrix to numeric types...")
genes_only_positive = genes_only_positive.apply(pd.to_numeric, errors='coerce')
genes_only_negative = genes_only_negative.apply(pd.to_numeric, errors='coerce')

genes_only_positive = genes_only_positive.dropna(axis=1)
genes_only_negative = genes_only_negative.dropna(axis=1)

common_genes = genes_only_positive.columns.intersection(genes_only_negative.columns)
genes_positive_clean = genes_only_positive[common_genes]
genes_negative_clean = genes_only_negative[common_genes]

print(f"Total clean genes ready for analysis: {len(common_genes)}")


print("\nSpinning up the statistical engine...")
print("Running T-tests on 489 genes. Please wait...")

results = []

for gene in common_genes:
    expr_pos = genes_positive_clean[gene]
    expr_neg = genes_negative_clean[gene]
    
    log2fc = expr_pos.mean() - expr_neg.mean()
    
    t_stat, p_val = stats.ttest_ind(expr_pos, expr_neg, equal_var=False)
    
    results.append({
        'Gene': gene,
        'Log2FoldChange': log2fc,
        'p_value': p_val
    })

results_df = pd.DataFrame(results)

results_df = results_df.sort_values('p_value')

print("\n--- Top 5 Most Significant Genes ---")
print(results_df.head())

print("\nApplying Benjamini-Hochberg FDR Correction...")

reject, pvals_corrected, _, _ = mt.multipletests(results_df['p_value'], alpha=0.05, method='fdr_bh')

results_df['FDR_adj_p_value'] = pvals_corrected

results_df['-Log10(FDR)'] = -np.log10(results_df['FDR_adj_p_value'])

print("\n--- Top 5 Genes (FDR Corrected) ---")
print(results_df[['Gene', 'Log2FoldChange', 'p_value', 'FDR_adj_p_value']].head())

print("\nGenerating the Volcano Plot...")


p_val_threshold = -np.log10(0.05) 
fc_threshold = 1.0 

def categorize_biomarker(row):
    if row['-Log10(FDR)'] >= p_val_threshold and row['Log2FoldChange'] >= fc_threshold:
        return 'Upregulated in ER+'
    elif row['-Log10(FDR)'] >= p_val_threshold and row['Log2FoldChange'] <= -fc_threshold:
        return 'Downregulated in ER+ (Upregulated in ER-)'
    else:
        return 'Not Significant'

results_df['Significance'] = results_df.apply(categorize_biomarker, axis=1)

plt.figure(figsize=(10, 8))
sns.scatterplot(
    data=results_df, 
    x='Log2FoldChange', 
    y='-Log10(FDR)', 
    hue='Significance',
    palette={
        'Upregulated in ER+': 'red', 
        'Downregulated in ER+ (Upregulated in ER-)': 'blue', 
        'Not Significant': 'grey'
    },
    alpha=0.7, 
    edgecolor=None
)

plt.axvline(fc_threshold, color='black', linestyle='--', alpha=0.5)
plt.axvline(-fc_threshold, color='black', linestyle='--', alpha=0.5)
plt.axhline(p_val_threshold, color='black', linestyle='--', alpha=0.5)

plt.title("Differential Gene Expression: ER+ vs ER- Breast Cancer")
plt.xlabel("Log2 Fold Change (Biological Impact)")
plt.ylabel("-Log10 FDR (Statistical Significance)")

top_genes = results_df.head(5)
for _, row in top_genes.iterrows():
    plt.text(row['Log2FoldChange'] + 0.05, row['-Log10(FDR)'], row['Gene'], 
             fontsize=10, fontweight='bold', color='black')

plt.tight_layout()
plt.show()

