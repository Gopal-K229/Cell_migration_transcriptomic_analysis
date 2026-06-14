#%%
import pandas as pd

ac = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/unfiltered/DESeq2_results_WB_vs_AC_lfc025.csv")
#qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/unfiltered/Qx_vs_Qx_ap_DEGs_lfc025.csv")
dtc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/unfiltered/DESeq2_results_dtc_ndtc_L2_lfc025.csv")
control = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/unfiltered/Controlcase_coelomocytes_vs_Muscle_DEGs_lfc025.csv")
#%%
ac = ac[ac['padj'] < 0.05]
ac = ac[ac['log2FoldChange'] > 0.25]
ac = ac.sort_values(by='log2FoldChange', ascending=False)

# qc = qc[qc['p_val_adj'] < 0.05]
# qc = qc[qc['avg_log2FC'] > 0.25]
# qc = qc.sort_values(by='avg_log2FC', ascending=False)

dtc = dtc[dtc['padj'] < 0.05]
dtc = dtc[dtc['log2FoldChange'] > 0.25]
dtc = dtc.sort_values(by='log2FoldChange', ascending=False)

control = control[control['p_val_adj'] < 0.05]
control = control[control['avg_log2FC'] > 0.25]
control = control.sort_values(by='avg_log2FC', ascending=False) 
#%%
ac.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/acfiltered_DEGs.csv", index=False)
# qc.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/qcfiltered_DEGs.csv", index=False)
dtc.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/dtcfiltered_DEGs.csv", index=False)
control.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/controlfiltered_DEGs.csv", index=False)
#%%

qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/unfiltered/Qxpa_qxa_DEGs_lfc_025.csv")
qc = qc[qc['p_val_adj'] < 0.05]
qc = qc[qc['avg_log2FC'] > 0.25]
qc = qc.sort_values(by='avg_log2FC', ascending=False)
qc.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/Qxpa_qxa_filtered_DEGs.csv", index=False)
