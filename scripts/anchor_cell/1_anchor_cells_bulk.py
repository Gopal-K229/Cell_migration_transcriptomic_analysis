#%%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob as glob
import os
import re
#%%
# read all the text files from the folder
files = glob.glob("/home/csb/cell_migration/data/Anchor_cell_gse228962/GSE228962_RAW/*.txt")

# to sort the file names in the order of AC1, AC2, AC3, WB1, WB2, WB3
def sort_key(file):
    name = os.path.basename(file)
    m = re.search(r'_DC_(AC|WB)(\d+)_', name)
    sample_type = m.group(1)
    replicate = int(m.group(2))
    type_order = 0 if sample_type == "AC" else 1
    return (type_order, replicate)
files = sorted(files, key=sort_key)

# appending all the cloumns from different files into one dataframe, using gene as index
dfs = []
for file in files:
    df = pd.read_csv(file, sep="\t", header=None, names=["gene", "count"])
    # use filename (without extension) as sample name
    sample_name = os.path.basename(file).replace("_gene_name.counts.txt", "")
    df = df.rename(columns={"count": sample_name})

    dfs.append(df)

final_df = dfs[0]
for df in dfs[1:]:
    final_df = final_df.merge(df, on="gene", how="left")
final_df = final_df.set_index("gene")
#%%
df = final_df
# take average of the three replicates for AC and WB
df["AC_avg"] = df[["GSM7146280_DC_AC1", "GSM7146281_DC_AC2", "GSM7146282_DC_AC3"]].mean(axis=1)
df["WB_avg"] = df[["GSM7146283_DC_WB1", "GSM7146284_DC_WB2", "GSM7146285_DC_WB3"]].mean(axis=1)

#%%
# log2 transform the average counts, adding a pseudocount of 1 to avoid log(0)
df["AC_log2"] = np.log2(df["AC_avg"] + 1)
df["WB_log2"] = np.log2(df["WB_avg"] + 1)

#%%
# plot the log2 average counts for AC and WB
plt.figure(figsize=(8, 6))
plt.scatter(df["AC_log2"], df["WB_log2"], alpha=0.5)
plt.xlabel("AC log2 average counts")
plt.ylabel("WB log2 average counts")
plt.title("Scatter plot of log2 average counts for AC and WB")
plt.grid()
plt.show()          
# %%
