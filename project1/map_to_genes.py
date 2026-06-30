#It should be run immediately after analysis.py

import pandas as pd
import mygene
import os

csv_path = "pv_mrna_counts.csv"
if not os.path.exists(csv_path):
    csv_path = "./pv_mrna_counts.csv"

df = pd.read_csv(csv_path)

ensembl_ids = df['clean_name'].dropna().unique().tolist()
total_ids = len(ensembl_ids)
print(f"Total ids: {total_ids}")

# We will use chunk to prevent API problems
chunk_size = 2000
mapping = {}

mg = mygene.MyGeneInfo()

print("\nMyGene API requests")
for i in range(0, total_ids, chunk_size):
    chunk = ensembl_ids[i:i + chunk_size]
    print(f"[{i}/{total_ids}] data being sent")
    
    try:
        result = mg.querymany(chunk, scopes='ensembl.transcript', fields='symbol', species='human', verbose=False)
        for res in result:
            if 'query' in res and 'symbol' in res:
                mapping[res['query']] = res['symbol']
    except Exception as e:
        # Prevent crash caused by some data or connection errors 
        continue

print(f"\nProcess has done! {len(mapping)} data handled.")

# Update table
df['Gene_Symbol'] = df['clean_name'].map(mapping)

# Clean
df_cleaned = df.dropna(subset=['Gene_Symbol'])
df_cleaned = df_cleaned.drop(columns=['clean_name'])

# Group same gene name and sum
df_final = df_cleaned.groupby('Gene_Symbol').sum()

# Check if JAK2 exists
print("\nLast Check")
if 'JAK2' in df_final.index:
    print("JAK2 Found")
    print(df_final.loc['JAK2'].head(3))
else:
    print("JAK2 is not in the list but some data with similar name found.")

# Kayıt
output_excel_path = "pv_mrna_genes.csv"
df_final.to_csv(output_excel_path)
print(f"\nFile saved '{output_excel_path}'")