import os
import json
import pandas as pd
import requests
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

# Dosya yolları
p2_p3_up_path = "c:/Users/kafal/Desktop/bioinf_fin/project3/common_P2_P3_upregulated.csv"
p2_p3_down_path = "c:/Users/kafal/Desktop/bioinf_fin/project3/common_P2_P3_downregulated.csv"


genes_to_analyze = []
if os.path.exists(p2_p3_up_path):
    genes_to_analyze.extend(pd.read_csv(p2_p3_up_path)["gene"].dropna().tolist())
if os.path.exists(p2_p3_down_path):
    genes_to_analyze.extend(pd.read_csv(p2_p3_down_path)["gene"].dropna().tolist())

genes_to_analyze = list(set(genes_to_analyze))
print(f"Number of genes: {len(genes_to_analyze)}")
print(f"Gene list: {genes_to_analyze}\n")

# Gene Functions
print("Getting gene functions")
gene_functions = []

for gene in genes_to_analyze:
    url = f"https://mygene.info/v3/query?q={gene}&scopes=symbol&fields=summary,name&species=human"
    try:
        response = requests.get(url).json()
        if response.get("hits"):
            hit = response["hits"][0]
            name = hit.get("name", "Not Know")
            summary = hit.get("summary", "No info found for this gene.")
            gene_functions.append({"gene": gene, "full_name": name, "function_summary": summary})
            print(f"[OK] {gene}.")
        else:
            gene_functions.append({"gene": gene, "full_name": "Not Found", "function_summary": "No Data in DB"})
    except Exception as e:
        print(f"ERROR: {gene} could not fetched: {e}")

df_functions = pd.DataFrame(gene_functions)
df_functions.to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/gene/gene_functions_summary.csv", index=False, encoding="utf-8")
print("\nGene functions saved as 'gene_functions_summary.csv'")


# CONNECTIONS BETWEEN GENES
print("\nSTRING-DB Part")

string_api_url = "https://string-db.org/api/json/network"

input_genes = "\n".join(genes_to_analyze)

params = {
    "identifiers": input_genes,
    "species": 9606,  # Homo sapiens
    "echo_query": 1,
    "caller_identity": "medical_student_project"
}

try:
    # POST
    response = requests.post(string_api_url, data=params)
    
    if response.status_code == 200:
        network_data = response.json()
        
        connections = []
        for edge in network_data:
            # Data
            gene_a = edge.get("preferredName_A")
            gene_b = edge.get("preferredName_B")
            score = edge.get("score")
            
            connections.append({
                "Gene_A": gene_a,
                "Gene_B": gene_b,
                "Confidence_Score": score
            })
        
        df_connections = pd.DataFrame(connections)
        
        if not df_connections.empty:
            # Handle bidirectional connections
            df_connections = df_connections.drop_duplicates(subset=["Gene_A", "Gene_B"])
            
            # Sort connections according to their scores
            df_connections = df_connections.sort_values(by="Confidence_Score", ascending=False)
            
            df_connections.to_csv("c:/Users/kafal/Desktop/bioinf_fin/project3/gene/gene_network_connections.csv", index=False)
            print(f"{len(df_connections)} PPI CONNECTIONS FOUND")
            print("Top 5 strongest connections:")
            print(df_connections.head(5))
        else:
            print("NO RELATION FOUND BETWEEN THESE GENES IN STRING-DB")
    else:
        print(f"STRING-DB API RESPONSED ERROR: {response.status_code}")
        
except Exception as e:
    print(f"Error in STRING-DB data fetching process: {e}")


# Protein-Protein Interaction (PPI)
print("\nPPI GRAPH")

csv_path = "c:/Users/kafal/Desktop/bioinf_fin/project3/gene/gene_network_connections.csv"

if os.path.exists(csv_path):
    df_net = pd.read_csv(csv_path)
    
    #Implement Graph Data Structure to Observe Relations 
    G = nx.Graph()
    
    # gene --> Node
    # score --> Edge 
    for idx, row in df_net.iterrows():
        G.add_edge(row["Gene_A"], row["Gene_B"], weight=row["Confidence_Score"])
        
    plt.figure(figsize=(10, 8))
    
    # Spring Layout
    pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    # Weight will be settled according to how big is it's score value
    edges = G.edges()
    weights = [G[u][v]['weight'] * 5 for u, v in edges]
    
    # Nodes
    nx.draw_networkx_nodes(G, pos, node_size=900, node_color="#4A90E2", alpha=0.9)
    
    # Edges
    nx.draw_networkx_edges(G, pos, edgelist=edges, width=weights, edge_color="grey", alpha=0.6)
    
    # Gene names
    nx.draw_networkx_labels(G, pos, font_size=10, font_weight="bold", font_family="sans-serif")
    
    plt.title("Polisitemia Vera (PV) - Protein-Protein Interaction (PPI) Network", fontsize=14, fontweight="bold", pad=20)
    plt.axis("off")
    
    # Save
    output_graph_path = "c:/Users/kafal/Desktop/bioinf_fin/project3/gene/pv_gene_ppi_network.png"
    plt.tight_layout()
    plt.savefig(output_graph_path, dpi=300)
    print(f"SUCCESS PPI Graph Saved: {output_graph_path}")
    
    plt.show()
else:
    print("Error! File not found")