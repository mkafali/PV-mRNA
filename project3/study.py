import GEOparse
import numpy as np
import pandas as pd
from scipy import stats
import os
import matplotlib.pyplot as plt
from matplotlib_venn import venn2, venn3

local_file = "c:/Users/kafal/Desktop/bioinf_fin/project3/GSE61629_family.soft.gz"
gse = GEOparse.get_GEO(filepath=local_file)

pv_samples = []
normal_samples = []

#clinic part
for gsm_id, gsm in gse.gsms.items():
    characteristics = gsm.metadata.get("characteristics_ch1", [])
    char_string = "".join(characteristics).lower()
    
    if "disease state: normal" in char_string or "control" in char_string or "healthy" in char_string:
        normal_samples.append(gsm_id)
    elif "disease state: pv" in char_string or "polycythemia vera" in char_string:
        pv_samples.append(gsm_id)

print("\nClassification Results")
print(f"Normal: {len(normal_samples)}")
print(f"PV: {len(pv_samples)}")

target_samples = normal_samples + pv_samples

# log conrol for normalization
expression_matrix = gse.pivot_samples(values="VALUE")
expression_matrix = expression_matrix[target_samples]

max_val = expression_matrix.values.max()
min_val = expression_matrix.values.min()
print(f"\nMatrix Max Value: {max_val}")
print(f"Matrix Min Value: {min_val}")

if max_val > 50:
    print("Warning: Data is NOT log2 transformed. Applying log2(x + 1)...")
    expression_matrix = np.log2(expression_matrix + 1)
else:
    print("Success: Data is already log2 transformed.")

# Gene names
gpl_id = list(gse.gpls.keys())[0]
gpl = gse.gpls[gpl_id]
probe_to_gene = gpl.table.set_index("ID")["Gene Symbol"].to_dict()

normal_data = expression_matrix[normal_samples].values
pv_data = expression_matrix[pv_samples].values

p_values = []
log2_fcs = []
gene_symbols = []
probe_ids = []

# T Test Part
for i, probe_id in enumerate(expression_matrix.index):
    gene_symbol = probe_to_gene.get(probe_id, np.nan)
    if pd.isna(gene_symbol) or gene_symbol == "" or "///" in str(gene_symbol):
        continue
        
    normal_row = normal_data[i, :]
    pv_row = pv_data[i, :]
    
    # Welch's T-Test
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

#control for proper data
upregulated = results_df[(results_df["p_value"] < 0.05) & (results_df["log2_FC"] > 1)]
downregulated = results_df[(results_df["p_value"] < 0.05) & (results_df["log2_FC"] < -1)]

print("\nFILTERING RESULTS")
print(f"Total Upregulated Genes: {upregulated.shape[0]}")
print(f"Total Downregulated Genes: {downregulated.shape[0]}")

upregulated.to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/upregulated.csv", index=False)
downregulated.to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/downregulated.csv", index=False)

# file io part
p2_up_path = "c:/Users/kafal/Desktop/bioinf_fin/project2/upregulated.csv"
p2_down_path = "c:/Users/kafal/Desktop/bioinf_fin/project2/downregulated.csv"

p1_up_path = "c:/Users/kafal/Desktop/bioinf_fin/project1/upregulated_DEGs.csv"
p1_down_path = "c:/Users/kafal/Desktop/bioinf_fin/project1/downregulated_DEGs.csv"

if os.path.exists(p2_up_path) and os.path.exists(p1_up_path):
    p1_up = set(pd.read_csv(p1_up_path)["gene"].dropna().unique())
    p1_down = set(pd.read_csv(p1_down_path)["gene"].dropna().unique())
    
    p2_up = set(pd.read_csv(p2_up_path)["gene"].dropna().unique())
    p2_down = set(pd.read_csv(p2_down_path)["gene"].dropna().unique())
    
    p3_up = set(upregulated["gene"].dropna().unique())
    p3_down = set(downregulated["gene"].dropna().unique())
    
    p2_p3_common_up = p2_up.intersection(p3_up)
    p2_p3_common_down = p2_down.intersection(p3_down)
    
    triple_common_up = p1_up.intersection(p2_up).intersection(p3_up)
    triple_common_down = p1_down.intersection(p2_down).intersection(p3_down)
    
    print("\n\n")
    print("COMPARISION")
    print("\n")
    print(f"Project 2 & Project 3 Common Upregulated Gene Number: {len(p2_p3_common_up)}")
    print(f"Project 2 & Project 3 Common Downregulated Gene Number: {len(p2_p3_common_down)}")
    print(f"--> Common upregulated gene number in all 3 projects: {len(triple_common_up)}")
    print(f"Common upregulated genes in all 3 projects: {list(triple_common_up)}")
    print(f"--> Common downregulated gene number in all 3 projects: {len(triple_common_down)}")
    
    pd.DataFrame({"gene": list(p2_p3_common_up)}).to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/common_P2_P3_upregulated.csv", index=False)
    pd.DataFrame({"gene": list(p2_p3_common_down)}).to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/common_P2_P3_downregulated.csv", index=False)
    
    pd.DataFrame({"gene": list(triple_common_up)}).to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/triple_common_upregulated.csv", index=False)
    pd.DataFrame({"gene": list(triple_common_down)}).to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/triple_common_downregulated.csv", index=False)
    print("\nSUCCESSLY SAVED AS CSV FILE")

    # VENN DIAGRAM FOR PROJECT2 AND PROJECT3
    plt.figure(figsize=(11, 5))
    plt.subplot(1, 2, 1)
    venv_2up = venn2([p2_up, p3_up], set_labels=('Project 2', 'Project 3'))
    plt.title("Project 2 & 3 Common Upregulated")
    
    plt.subplot(1, 2, 2)
    venv_2down = venn2([p2_down, p3_down], set_labels=('Project 2', 'Project 3'))
    plt.title("Project 2 & 3 Common Downregulated")
    
    plt.tight_layout()
    plt.savefig("c:/Users/kafal/Desktop/bioinf_fin/project3/p2_p3_intersection_venn.png", dpi=300)

    # VENN DIAGRAM FOR 3 PROJECTS
    plt.figure(figsize=(11, 5))
    plt.subplot(1, 2, 1)
    venn3([p1_up, p2_up, p3_up], set_labels=('Project 1', 'Project 2', 'Project 3'))
    plt.title("Upgregulated In 3 Projects")
    
    plt.subplot(1, 2, 2)
    venn3([p1_down, p2_down, p3_down], set_labels=('Project 1', 'Project 2', 'Project 3'))
    plt.title("Downgregulated In 3 Projects")
    
    plt.tight_layout()
    plt.savefig("c:/Users/kafal/Desktop/bioinf_fin/project3/triple_intersection_venn.png", dpi=300)

    # GRAPH FOR THIS PROJECT (PROJECT3)
    plt.figure(figsize=(8, 6))
    plt.scatter(results_df["log2_FC"], -np.log10(results_df["p_value"]), c="grey", alpha=0.3, label="Not Significant")
    plt.scatter(upregulated["log2_FC"], -np.log10(upregulated["p_value"]), c="red", alpha=0.7, label="Upregulated")
    plt.scatter(downregulated["log2_FC"], -np.log10(downregulated["p_value"]), c="blue", alpha=0.7, label="Downregulated")
    
    #important genes
    important_genes = ["IFI27", "FECH", "ALAS2", "PROS1", "RHAG", "AHSP", "MMP8"]
    for idx, row in results_df.iterrows():
        if row["gene"] in important_genes:
            # control for proper data
            if row["p_value"] < 0.05 and abs(row["log2_FC"]) > 1:
                plt.annotate(row["gene"], (row["log2_FC"], -np.log10(row["p_value"])), 
                             textcoords="offset points", xytext=(0,10), ha='center', weight='bold')
            
    plt.axhline(-np.log10(0.05), color="black", linestyle="--", alpha=0.5)
    plt.axvline(1, color="black", linestyle="--", alpha=0.5)
    plt.axvline(-1, color="black", linestyle="--", alpha=0.5)
    plt.title("GSE61629 Volcano Plot")
    plt.xlabel("Log2 Fold Change")
    plt.ylabel("-Log10 p-value")
    plt.legend()
    plt.tight_layout()
    plt.savefig("c:/Users/kafal/Desktop/bioinf_fin/project3/project3_volcano_plot.png", dpi=300)
    print("Grafik kaydedildi: project3_volcano_plot.png")
    
    plt.show()
else:
    print("\nNo csv file found for prior projects")