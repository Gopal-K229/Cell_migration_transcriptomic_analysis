#%%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from io import StringIO
#%%
AC1=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_01_51ac/rgs_fisher_cat1.csv")
AC2=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_01_51ac/rgs_fisher_cat2.csv")
AC3=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_01_51ac/rgs_fisher_cat3.csv")

qc1=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-05-2026-18_13_06qc/rgs_fisher_cat1.csv")
qc2=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-05-2026-18_13_06qc/rgs_fisher_cat2.csv")
qc3=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-05-2026-18_13_06qc/rgs_fisher_cat3.csv")

dtc1=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_46dtc/rgs_fisher_cat1.csv")
dtc2=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_46dtc/rgs_fisher_cat2.csv")
dtc3=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_46dtc/rgs_fisher_cat3.csv")

C1=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_02control/rgs_fisher_cat1.csv")
C2=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_02control/rgs_fisher_cat2.csv")
C3=pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_02control/rgs_fisher_cat3.csv")

#%%
def plotbubbleplot(df):
    df = df[df['PValue'] < 0.05]
    df['log10_PValue'] = -np.log10(df['PValue'])
    df = df.sort_values(by='RGS', ascending=True)
    plt.figure(figsize=(8, 12))
    scatter = plt.scatter(
        x=df['RGS'], 
        y=df['Category'], 
        s=df['RGS'] * 10,  
        c=df['log10_PValue'], 
        cmap='hot_r',   
        alpha=0.8,
        edgecolors="white", 
        linewidth=0.5
    )
    cbar = plt.colorbar(scatter)
    cbar.set_label('-log10(P-Value)', rotation=270, labelpad=20, fontsize=12)
    plt.title("Category Enrichment", fontsize=16, fontweight='bold', pad=15)
    plt.xlabel("RGS (Gene Count)", fontsize=14)
    plt.ylabel("Category", fontsize=14)
    plt.xticks(fontsize=12)
    plt.yticks(fontsize=12)
    plt.grid(True, linestyle='--', alpha=0.5, axis='x')
    plt.tight_layout()
    plt.subplots_adjust(left=0.4, bottom=0.1)
    plt.show()
#%%
plotbubbleplot(AC1)
plotbubbleplot(AC2)
plotbubbleplot(AC3)

plotbubbleplot(qc1)
plotbubbleplot(qc2)
plotbubbleplot(qc3)

plotbubbleplot(dtc1)
plotbubbleplot(dtc2)
plotbubbleplot(dtc3)

plotbubbleplot(C1)
plotbubbleplot(C2)
plotbubbleplot(C3)

# %%