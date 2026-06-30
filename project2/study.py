import GEOparse
import numpy as np
import pandas as pd
from scipy import stats
import os
import matplotlib.pyplot as plt
from matplotlib_venn import venn2

local_file = "GSE103237_family.soft.gz"

gse = GEOparse.get_GEO(filepath=local_file)

print("Title:", gse.metadata.get("title"))
print("GSE Metadata keys", list(gse.metadata.keys()))


all_gsms = list(gse.gsms.keys())
print(f"Total subject: {len(all_gsms)}")


first_gsm_id = all_gsms[0]
first_patient = gse.gsms[first_gsm_id]


print(first_patient.metadata.keys())
print(first_patient.metadata.get("status"))

print("Patient's clinic characteristic:", first_patient.metadata.get("characteristics_ch1"))


pv_samples = []
normal_samples = []
et_samples = []

for gsm_id, gsm in gse.gsms.items():
    characteristics = gsm.metadata.get("characteristics_ch1", [])
    char_string = "".join(characteristics).lower()
    
    if "normal" in char_string or "healthy" in char_string:
        normal_samples.append(gsm_id)
    elif "polycythemia vera" in char_string or "pv" in char_string:
        pv_samples.append(gsm_id)
    elif "essential thrombocythemia" in char_string or "et" in char_string:
        et_samples.append(gsm_id)


print("\nClassification Results")
print(f"Normal: {len(normal_samples)}")
print(f"PV: {len(pv_samples)}")
print(f"ET: {len(et_samples)}")

#control if we checked all subjects
print(len(all_gsms) == len(normal_samples) + len(pv_samples) + len(et_samples))

target_samples = normal_samples + pv_samples
labels = ["normal"] * len(normal_samples) + ["pv"] * len(pv_samples)

labels = np.array(labels)
target_samples = np.array(target_samples)

expression_matrix = gse.pivot_samples(values="VALUE")
expression_matrix = expression_matrix[target_samples]

print("\nMatrix Details")
print("Matrix shape:", expression_matrix.shape)
print(expression_matrix.head())

#control if log2 already implied
print(expression_matrix.values.max())
print(expression_matrix.values.min())


gpl_id = list(gse.gpls.keys())[0]
gpl = gse.gpls[gpl_id]
probe_to_gene = gpl.table.set_index("ID")["Gene Symbol"].to_dict()

normal_data = expression_matrix[normal_samples].values
pv_data = expression_matrix[pv_samples].values

p_values = []
log2_fcs = []
gene_symbols = []
probe_ids = []

for i, probe_id in enumerate(expression_matrix.index):
    gene_symbol = probe_to_gene.get(probe_id, np.nan)
    if pd.isna(gene_symbol) or gene_symbol == "" or "///" in str(gene_symbol):
        continue
        
    normal_row = normal_data[i, :]
    pv_row = pv_data[i, :]
    
    t_stat, p_val = stats.ttest_ind(pv_row, normal_row, equal_var=False)
    
    mean_normal = np.mean(normal_row)
    mean_pv = np.mean(pv_row)
    log2_fc = mean_pv - mean_normal
    
    p_values.append(p_val)
    log2_fcs.append(log2_fc)
    gene_symbols.append(gene_symbol)
    probe_ids.append(probe_id)

results_df = pd.DataFrame({
    "probe_id": probe_ids,
    "gene": gene_symbols,
    "p_value": p_values,
    "log2_FC": log2_fcs
})

results_df = results_df.dropna()

print("\nStatistical Analysis Results")
print(results_df.head(10))
print("Total analyzed genes:", results_df.shape[0])


#file io part


upregulated = results_df[(results_df["p_value"] < 0.05) & (results_df["log2_FC"] > 1)]

downregulated = results_df[(results_df["p_value"] < 0.05) & (results_df["log2_FC"] < -1)]

print("\nFILTERING RESULTS")
print(f"Total Upregulated Genes: {upregulated.shape[0]}")
print(f"Total Downregulated Genes: {downregulated.shape[0]}")

print("\nTop 10 Upregulated Genes:")
print(upregulated.sort_values(by="log2_FC", ascending=False).head(10))

print("\nTop 10 Downregulated Genes:")
print(downregulated.sort_values(by="log2_FC", ascending=True).head(10))

upregulated.to_csv("upregulated.csv", index=False)
downregulated.to_csv("downregulated.csv", index=False)
print("\nFiles saved successfully as CSV!")


rna_up_path = "../project1/upregulated_DEGs.csv"
rna_down_path = "../project1/downregulated_DEGs.csv"

if os.path.exists(rna_up_path) and os.path.exists(rna_down_path):
    rna_up_df = pd.read_csv(rna_up_path)
    rna_down_df = pd.read_csv(rna_down_path)
    
    rna_up_genes = set(rna_up_df["gene"].dropna().unique())
    rna_down_genes = set(rna_down_df["gene"].dropna().unique())
    
    array_up_genes = set(upregulated["gene"].dropna().unique())
    array_down_genes = set(downregulated["gene"].dropna().unique())
    
    common_up = rna_up_genes.intersection(array_up_genes)
    common_down = rna_down_genes.intersection(array_down_genes)
    
    print("\n\n")
    print("MULTI-STUDY CROSS-VALIDATION RESULTS")
    print("\n")
    print(f"RNA-Seq project total upregulated gene: {len(rna_up_genes)}")
    print(f"Microarray project total upregulated gene: {len(array_up_genes)}")
    print(f"--> Common total upregulated gene: {len(common_up)}")
    
    print(f"\nRNA-Seq project total downregulated gene: {len(rna_down_genes)}")
    print(f"Microarray project total downregulated gene: {len(array_down_genes)}")
    print(f"--> Common total downregulated gene: {len(common_down)}")
    

    print("\nTop 15 Common Upregulated Genes:")
    print(list(common_up)[:15])
    
    print("\nTop 15 Common Downregulated Genes:")
    print(list(common_down)[:15])
    
    pd.DataFrame({"common_upregulated_genes": list(common_up)}).to_csv("common_upregulated.csv", index=False)
    pd.DataFrame({"common_downregulated_genes": list(common_down)}).to_csv("common_downregulated.csv", index=False)
else:
    print("\n upregulated_DEGs.csv veya downregulated_DEGs.csv could not find.")



plt.figure(figsize=(8, 6))

plt.scatter(results_df["log2_FC"], -np.log10(results_df["p_value"]), c="grey", alpha=0.3, label="Not Significant")
plt.scatter(upregulated["log2_FC"], -np.log10(upregulated["p_value"]), c="red", alpha=0.7, label="Upregulated")
plt.scatter(downregulated["log2_FC"], -np.log10(downregulated["p_value"]), c="blue", alpha=0.7, label="Downregulated")

for idx, row in results_df.iterrows():
    if row["gene"] in ["ANXA1", "IFI27", "NAMPT", "SPARC"]:
        plt.annotate(row["gene"], (row["log2_FC"], -np.log10(row["p_value"])), textcoords="offset points", xytext=(0,10), ha='center', weight='bold')

plt.axhline(-np.log10(0.05), color="black", linestyle="--", alpha=0.5)
plt.axvline(1, color="black", linestyle="--", alpha=0.5)
plt.axvline(-1, color="black", linestyle="--", alpha=0.5)

plt.title("GSE103237 Volcano Plot")
plt.xlabel("Log2 Fold Change")
plt.ylabel("-Log10 p-value")
plt.legend()
plt.tight_layout()
plt.savefig("microarray_volcano_plot.png", dpi=300)
print("\nVolcano plot saved successfully as microarray_volcano_plot.png!")


#VENV DIAGRAM
if 'rna_up_genes' in locals():
    plt.figure(figsize=(10, 5))
    
    plt.subplot(1, 2, 1)
    venn2(
        subsets=(len(rna_up_genes - array_up_genes), len(array_up_genes - rna_up_genes), len(common_up)),
        set_labels=('Project1 Up', 'Project2 Up')
    )
    plt.title("Upregulated Genes Intersection")

    plt.subplot(1, 2, 2)
    venn2(
        subsets=(len(rna_down_genes - array_down_genes), len(array_down_genes - rna_down_genes), len(common_down)),
        set_labels=('Project1 Down', 'Project2 Down')
    )
    plt.title("Downregulated Genes Intersection")

    plt.tight_layout()
    plt.savefig("study_intersection_venn.png", dpi=300)
    print("Venn diagrams saved successfully as study_intersection_venn.png!")

plt.show()