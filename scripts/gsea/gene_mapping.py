#%%
import pandas as pd
import re
import numpy as np
#%%
gtf_file = "/home/csb/cell_migration/data/linker_cell/ref/Caenorhabditis_elegans.WBcel235.110.gtf"
df = pd.read_csv("/home/csb/cell_migration/output_files/linker_cell/linker_pool_gene_counts.csv")
df.rename(columns={'Unnamed: 0': 'gene'}, inplace=True)
mapping = {}

with open(gtf_file) as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        attributes = fields[8]

        gene_id = re.search('gene_id "([^"]+)"', attributes)
        gene_name = re.search('gene_name "([^"]+)"', attributes)

        if gene_id and gene_name:
            mapping[gene_id.group(1)] = gene_name.group(1)

genes = df["gene"].tolist()

for g in genes:
    print(g, mapping.get(g))

df["gene_name"] = df["gene"].apply(lambda x: mapping.get(x, x))
df=df[['gene_name', 'linker_cell', 'pool_cell']]
# %%
df['log2FC'] = np.log2(df['linker_cell'] + 1) - np.log2(df['pool_cell'] + 1)
#%%
rnk = df[['gene_name', 'log2FC']].sort_values(by='log2FC', ascending=False)
#%%
df.to_csv("/home/csb/cell_migration/output_files/linker_cell/linker_pool_gene_counts.csv", index=False)