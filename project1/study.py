#It should be run immediately after fix_samples.py

import csv
import GEOparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import random
from scipy.stats import ks_2samp
import seaborn as sns
import matplotlib

#At first did not use geoparse because I did not want to deal with pandas
#But I had to classify my samples

with open("pv_mrna_final_genes.csv") as csvfile:
    reader = csv.reader(csvfile, delimiter=",")
    reader_np = np.array(list(reader))

samples = reader_np[0, 1:]
genes = reader_np[1:, 0]
data = reader_np[1:, 1:]
data = data.astype(float) #for numpy

""" print(data.shape)
print(genes.shape)
print(samples.shape) """


#Sample classification part:

pv_indices = []
normal_indices = []
thrombo_indices = []

gse = GEOparse.get_GEO(geo="GSE288706", destdir="./")


for gsm_id, gsm in gse.gsms.items():
    description = gsm.metadata.get("description")[1]
    title = gsm.metadata.get("geo_accession")[0]
    if "Healthy" in description:
        normal_indices.append(title)
    elif "Thrombocythemia" in description:
        thrombo_indices.append(title)
    else:
        pv_indices.append(title)

    
#so, we have classified our samples -> pv, normal, thrombocythemia

#now get rid of thrombocythemia since our interest is pv

labels = []

for sample_id in samples:
    if sample_id in gse.gsms:
        gsm = gse.gsms[sample_id]
        description = gsm.metadata.get("description")[1]
        
        if "Healthy" in description:
            labels.append("normal")
        elif "Thrombocythemia" in description:
            labels.append("thrombo")
        else:
            labels.append("pv")
    else:
        labels.append("unknown")

labels = np.array(labels)

#eliminate thrombo

condition = (labels != "thrombo")

data = data[:, condition]
samples = samples[condition]
labels = labels[condition]


#Statistics parts:

#PART 1:

for j in range(data.shape[1]):
    column_sum = sum(data[:,j])
    
    data[:,j] = data[:,j] / column_sum * 1000000

mean_CPM_normal = data[:, labels == "normal"].mean(axis=1)
mean_CPM_pv = data[:, labels == "pv"].mean(axis=1)

"""
get gene if has mean > 5
to_keep = (mean_CPM_pv >= 5) | (mean_CPM_normal >= 5)

"""

#I want to find top %5 expressed genes

max_means = np.maximum(mean_CPM_normal, mean_CPM_pv)

threshold_95 = np.percentile(max_means, 95)

to_keep = max_means >= threshold_95

data = data[to_keep, :]
genes = genes[to_keep]


#ks test

p_values = []
log2_FCs = []
epsilon = 1  

for i in range(data.shape[0]):
    normal_group = data[i, labels == "normal"]
    pv_group = data[i, labels == "pv"]

    ks_statistic, p_value = ks_2samp(normal_group, pv_group)
    p_values.append(p_value)

    normal_mean = np.mean(normal_group)
    pv_mean = np.mean(pv_group)

    FC = (pv_mean + epsilon) / (normal_mean + epsilon)
    log2_FC = np.log2(FC)
    log2_FCs.append(log2_FC)


p_values = np.array(p_values)
log2_FCs = np.array(log2_FCs)

#BONFERRONI
p_values_bonf = p_values * len(genes)

to_keep = (p_values <= 0.05) & (np.abs(log2_FCs) >= 1)

sig_genes = genes[to_keep]
sig_log2_FCs = log2_FCs[to_keep]
sig_p_values_bonf = p_values_bonf[to_keep]
sig_data = data[to_keep, :]

print(f"Number of DEGs: {len(sig_genes)}")
print(f"Total number of genes: {len(genes)}")
print(f"DEG percentage: {len(sig_genes) / len(genes) * 100}%")
print()
print(f"Number of upregulated DEGs: {np.sum(sig_log2_FCs > 0)}")
print(f"Number of downregulated DEGs: {np.sum(sig_log2_FCs < 0)}")

# Upregulated
output_file_up = "upregulated_DEGs.csv" 
with open(output_file_up, mode='w', newline='') as file:
    writer = csv.writer(file)
    writer.writerow(["gene", "p_value_bonf", "log2_FC"])
    for i in range(len(sig_genes)):
        if sig_log2_FCs[i] > 0:
            writer.writerow([sig_genes[i], sig_p_values_bonf[i], sig_log2_FCs[i]])

# Downregulated
output_file_down = "downregulated_DEGs.csv"
with open(output_file_down, mode='w', newline='') as file:
    writer = csv.writer(file)
    writer.writerow(["gene", "p_value_bonf", "log2_FC"])
    for i in range(len(sig_genes)):
        if sig_log2_FCs[i] < 0:
            writer.writerow([sig_genes[i], sig_p_values_bonf[i], sig_log2_FCs[i]])


#Graph

# Normal and PV columns
normal_cols = np.where(labels == "normal")[0]
pv_cols = np.where(labels == "pv")[0]
sorted_col_indices = np.concatenate([normal_cols, pv_cols])

# Sort
heatmap_data = sig_data[:, sorted_col_indices]
heatmap_labels = labels[sorted_col_indices]
heatmap_samples = samples[sorted_col_indices]


up_indices = np.where(sig_log2_FCs > 0)[0]
up_sorted = up_indices[np.argsort(sig_log2_FCs[up_indices])[::-1]][:] # Max positive log2FC's

down_indices = np.where(sig_log2_FCs < 0)[0]
down_sorted = down_indices[np.argsort(sig_log2_FCs[down_indices])][:] # Max negative log2FC's

selected_gene_indices = np.concatenate([up_sorted, down_sorted])

heatmap_data = heatmap_data[selected_gene_indices, :]
selected_gene_names = sig_genes[selected_gene_indices]

# Row means and row standard deviations
row_means = heatmap_data.mean(axis=1, keepdims=True)
row_stds = heatmap_data.std(axis=1, keepdims=True)

# Prevent division by 0
row_stds[row_stds == 0] = 1.0
heatmap_data_zscore = (heatmap_data - row_means) / row_stds


# SEABORN

matplotlib.use('Agg')

fig, ax = plt.subplots(figsize=(10, 30))
cmap = sns.diverging_palette(240, 10, as_cmap=True)

# Heatmap
sns.heatmap(
    heatmap_data_zscore, 
    cmap=cmap, 
    center=0,
    vmax=2, vmin=-2, # (-2 and +2 std)
    xticklabels=heatmap_samples, 
    yticklabels=selected_gene_names,
    cbar_kws={'label': 'Z-Score Expression change'},
    ax=ax,
    linewidths=0.5
)

ax.set_title("Normal vs PV", fontsize=14, fontweight='bold', pad=20)
ax.set_xlabel("Patients / Samples", fontsize=12, labelpad=10)
ax.set_ylabel("Critical Genes", fontsize=12)

plt.xticks(rotation=45, ha='right')
plt.yticks(rotation=0)

# Save
output_image = "heatmap.png"
plt.savefig(output_image, dpi=300, bbox_inches='tight')
plt.close()

print("Graph is ready")
print(f"Heatmap saved: '{output_image}'")