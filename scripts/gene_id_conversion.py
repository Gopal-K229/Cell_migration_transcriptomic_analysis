#%%
import pandas as pd
import requests
#%%
# genelist_df = pd.read_csv("/home/csb/cell_migration/output_files/AC/tempgenelist.csv")
# mapping_df = pd.read_csv("/home/csb/cell_migration/gene_id_mapping.csv")
# merged_names = genelist_df.merge(
#     mapping_df[['Gene name', 'Gene stable ID']], 
#     left_on='gene', 
#     right_on='Gene name', 
#     how='left'
# )
# merged_ids = genelist_df.merge(
#     mapping_df[['Transcript stable ID', 'Gene stable ID']], 
#     left_on='gene', 
#     right_on='Gene stable ID', 
#     how='left'
# )
# genelist_df['Gene stable ID'] = merged_names['Gene stable ID'].fillna(merged_ids['Gene stable ID'])
# print(genelist_df[['gene', 'Gene stable ID']])
# #%%
# anchorcell_DEG_wormbaseids=genelist_df[['Gene stable ID']]
# anchorcell_DEG_wormbaseids=anchorcell_DEG_wormbaseids.drop_duplicates().dropna()
# # anchorcell_DEG_wormbaseids.to_csv("/home/csb/cell_migration/output_files/AC/anchorcell_DEG_wormbaseids.csv", index=False)

# #%%
# df = pd.read_excel("/home/csb/cell_migration/data/q_neuro/media-15.xlsx", sheet_name="DEG_Q.a_vs_Q.p")
#%%
def mapgeneids(genelist_df):
    mapping_df = pd.read_csv("/home/csb/cell_migration/gene_id_mapping.csv")

    merged_names = genelist_df.merge(
        mapping_df[['Gene name', 'Gene stable ID']], 
        left_on='Gene',  # change this to the appropriate column name in genelist_df
        right_on='Gene name', 
        how='left'
    )
    merged_ids = genelist_df.merge(
        mapping_df[['Transcript stable ID', 'Gene stable ID']], 
        left_on='Gene', 
        right_on='Gene stable ID', 
        how='left'
    )
    genelist_df['Gene stable ID'] = merged_names['Gene stable ID'].fillna(merged_ids['Gene stable ID'])
    return genelist_df[['Gene', 'Gene stable ID']]

#%%

ac = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/acfiltered_DEGs.csv")
ac_mapped = mapgeneids(ac)
ac_mapped = ac_mapped.drop_duplicates().dropna()
ac_mapped.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/anchorcell_DEG_wormbaseids.csv", index=False)

#%%
qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/qcfiltered_DEGs.csv")
qc_mapped = mapgeneids(qc)
qc_mapped = qc_mapped.drop_duplicates().dropna()
qc_mapped.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/qx_vs_qx_ap_DEG_wormbaseids.csv", index=False)
#%%
qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/Qxpa_qxa_filtered_DEGs.csv")
qc_mapped = mapgeneids(qc)
qc_mapped = qc_mapped.drop_duplicates().dropna()
qc_mapped.to_csv("/home/csb/cell_migration/output_files/DEGs/filtered/Qxpa_qxa_DEG_wormbaseids.csv", index=False)

# %%

ac = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/anchorcell_DEG_wormbaseids.csv")
#qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/qx_vs_qx_ap_DEG_wormbaseids.csv")
dtc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/dtcfiltered_DEGs.csv")
control = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/controlfiltered_DEGs.csv")
#%%
# make a new dataframe 
acwormcat_df = pd.DataFrame({'Wormbase ID': ac['Gene stable ID']})
#qcwormcat_df = pd.DataFrame({'Wormbase ID': qc['Gene stable ID']})
dtcwormcat_df = pd.DataFrame({'Wormbase ID': dtc['gene']})
controlwormcat_df = pd.DataFrame({'Wormbase ID': control['Gene']})

#%%
acwormcat_df.to_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_inputs/anchorcell_DEG_wormbaseids_for_wormcat.csv", index=False)
##qcwormcat_df.to_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_inputs/qx_vs_qx_ap_DEG_wormbaseids_for_wormcat.csv", index=False)
dtcwormcat_df.to_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_inputs/dtc_DEG_wormbaseids_for_wormcat.csv", index=False)
controlwormcat_df.to_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_inputs/control_DEG_wormbaseids_for_wormcat.csv", index=False)
# %%

qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/filtered/Qxpa_qxa_DEG_wormbaseids.csv")
qcwormcat_df = pd.DataFrame({'Wormbase ID': qc['Gene stable ID']})
qcwormcat_df.to_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_inputs/Qxpa_qxa_DEG_wormbaseids.csv", index=False)

#%%