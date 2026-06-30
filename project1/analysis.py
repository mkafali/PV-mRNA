#It should be run first

import pandas as pd
import tarfile
import io
import os

tar_path = "GSE288706_Salmon_quantification.tar.gz"

if not os.path.exists(tar_path):
    print("Error. Check pathway")
    exit()

print("Files are reading")

all_samples = {}

with tarfile.open(tar_path, "r:gz") as tar:
    for member in tar.getmembers():
        if member.isfile() and member.name.endswith(".sf"):
            
            sample_name = os.path.basename(member.name).split('_')[0]
            
            f = tar.extractfile(member)
            if f:
                content = f.read().decode('utf-8')
                # seperate by \t
                df = pd.read_csv(io.StringIO(content), sep="\t")
                
                if 'Name' in df.columns and 'NumReads' in df.columns:
                    df['clean_name'] = df['Name'].astype(str).str.split('.').str[0]
                    
                    df_grouped = df.groupby('clean_name')['NumReads'].sum()
                    all_samples[sample_name] = df_grouped

expression_df = pd.DataFrame(all_samples)

print(f"\nmRNA matrix is ready")
print(f"Total row: {len(expression_df)}")
print(f"total sample (colon): {len(expression_df.columns)}")

print("\n First 10 row:")
print(expression_df.head(10))

output_path = "pv_mrna_counts.csv"
expression_df.to_csv(output_path)
print(f"\n-> file saved to : '{output_path}'")