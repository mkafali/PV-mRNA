#It should be run immediately after map_to_genes.py

import GEOparse
import pandas as pd
import os

print("Downloading GEO Dataset")
gse = GEOparse.get_GEO(geo="GSE288706", destdir="./")

mapping_dict = {}

print("\nMetadata iteration")
for gsm_id, gsm in gse.gsms.items():
    supp_files = gsm.metadata.get("supplementary_file_1", [])
    if not supp_files:
        continue
    
    file_url = supp_files[0]
    file_name = file_url.split('/')[-1]
    
    fer_id = ""
    for part in file_name.split('_'):
        if part.startswith('FER'):
            fer_id = part
            break
            
    if fer_id:
        # match fer and gsm
        mapping_dict[fer_id] = gsm_id

# Control
print(f"--> Total {len(mapping_dict)} FER <--> GSM matching found.")


input_file = "pv_mrna_genes.csv"
output_file = "pv_mrna_final_genes.csv"

if not os.path.exists(input_file):
    raise FileNotFoundError(f"Err: no file found in {input_file}")

print(f"\n {input_file} is reading")
df = pd.read_csv(input_file, index_col=0)

# Convert FER -> GSM
print("\nConverting process")
print("-" * 50)

successful_renames = {}
for col in df.columns:
    if col in mapping_dict:
        successful_renames[col] = mapping_dict[col]
        print(f"CHANGED: [ {col} ] ---> [ {mapping_dict[col]} ] ")
    else:
        print(f"No corresponding data for [ {col} ]")

print("-" * 50)

df.rename(columns=successful_renames, inplace=True)

# Save
df.to_csv(output_file)
print(f"\nMatrix saved into :\n--> {output_file}")