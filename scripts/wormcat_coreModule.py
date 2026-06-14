#%%
import pandas as pd

ac = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_01_51ac/rgs_and_categories.csv")
qc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-05-2026-18_13_06qc/rgs_and_categories.csv")
dtc = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_46dtc/rgs_and_categories.csv")
con = pd.read_csv("/home/csb/cell_migration/output_files/DEGs/wormcat_output/RGS_Apr-04-2026-18_03_02control/rgs_and_categories.csv")

#%%
ac = ac[ac['Category.1'].isin(['Trafficking', 'Signaling', 'Cytoskeleton', 'Extracellular material'])]
qc = qc[qc['Category.1'].isin(['Trafficking', 'Signaling', 'Cytoskeleton', 'Extracellular material'])]
dtc = dtc[dtc['Category.1'].isin(['Trafficking', 'Signaling', 'Cytoskeleton', 'Extracellular material'])]   
con = con[con['Category.1'].isin(['Trafficking', 'Signaling', 'Cytoskeleton', 'Extracellular material'])]
# %%
cytoskeleton_ac = ac[ac['Category.1'] == 'Cytoskeleton']
cytoskeleton_qc = qc[qc['Category.1'] == 'Cytoskeleton']
cytoskeleton_dtc = dtc[dtc['Category.1'] == 'Cytoskeleton']
cytoskeleton_con = con[con['Category.1'] == 'Cytoskeleton']
#%%
cytoskeleton = pd.concat([cytoskeleton_ac, cytoskeleton_qc, cytoskeleton_dtc, cytoskeleton_con], ignore_index=True)
cytoskeleton = cytoskeleton.drop_duplicates(subset=['Wormbase.ID']) 
#%%
genes_ac = set(cytoskeleton_ac['Wormbase.ID'])
genes_qc = set(cytoskeleton_qc['Wormbase.ID'])
genes_dtc = set(cytoskeleton_dtc['Wormbase.ID'])
genes_con = set(cytoskeleton_con['Wormbase.ID'])
#%%
import matplotlib.pyplot as plt
from venn import venn
data = {
    "Anchor Cell (AC)": genes_ac,
    "QC": genes_qc,
    "DTC": genes_dtc,
    "Control": genes_con
}
plt.figure(figsize=(10, 10))
venn(data)
plt.title("Cytoskeleton Gene Overlap (4 Sets)")
plt.show()

#%%
common_all = genes_ac & genes_qc & genes_dtc & genes_con

# 2. Common across exactly THREE sets (Intersection of 3, excluding the 4th)
common_ac_qc_dtc = (genes_ac & genes_qc & genes_dtc) - genes_con
common_ac_qc_con = (genes_ac & genes_qc & genes_con) - genes_dtc
common_ac_dtc_con = (genes_ac & genes_dtc & genes_con) - genes_qc
common_qc_dtc_con = (genes_qc & genes_dtc & genes_con) - genes_ac

# 3. Common across exactly TWO sets (Intersection of 2, excluding the other 2)
common_ac_qc  = (genes_ac & genes_qc) - (genes_dtc | genes_con)
common_ac_dtc = (genes_ac & genes_dtc) - (genes_qc | genes_con)
common_ac_con = (genes_ac & genes_con) - (genes_qc | genes_dtc)
common_qc_dtc = (genes_qc & genes_dtc) - (genes_ac | genes_con)
common_qc_con = (genes_qc & genes_con) - (genes_ac | genes_dtc)
common_dtc_con = (genes_dtc & genes_con) - (genes_ac | genes_qc)

# 4. Unique to ONE specific set (In 1, excluding the other 3)
unique_ac  = genes_ac - (genes_qc | genes_dtc | genes_con)
unique_qc  = genes_qc - (genes_ac | genes_dtc | genes_con)
unique_dtc = genes_dtc - (genes_ac | genes_qc | genes_con)
unique_con = genes_con - (genes_ac | genes_qc | genes_dtc)

#%%
cytoskeleton_common_all = cytoskeleton[cytoskeleton['Wormbase.ID'].isin(common_all)]
#%%
unique_ac
WBGene00000203
WBGene00000395
WBGene00001018
WBGene00003485
WBGene00006530
WBGene00006649
WBGene00006874
WBGene00009987
WBGene00016866
WBGene00044609

unique_dtc
WBGene00000199
WBGene00000942
WBGene00002081
WBGene00002125
WBGene00002129
WBGene00002130
WBGene00002131
WBGene00002132
WBGene00002140
WBGene00002184
WBGene00002217
WBGene00002225
WBGene00003516
WBGene00004121
WBGene00006407
WBGene00006793
WBGene00008887
WBGene00011145
WBGene00011292
WBGene00011308
WBGene00016106
WBGene00017013
WBGene00017184
WBGene00019608
WBGene00019792
WBGene00021016
WBGene00022737

unique_qc
WBGene00000066
WBGene00003085
WBGene00003171
WBGene00003930
WBGene00006529
WBGene00006536
WBGene00006537

#%%

signalling_ac = ac[ac['Category.1'] == 'Signaling']
signalling_qc = qc[qc['Category.1'] == 'Signaling']
signalling_dtc = dtc[dtc['Category.1'] == 'Signaling']
signalling_con = con[con['Category.1'] == 'Signaling']
#%%
signalling = pd.concat([signalling_ac, signalling_qc, signalling_dtc, signalling_con], ignore_index=True)
signalling = signalling.drop_duplicates(subset=['Wormbase.ID']) 
#%%
genes_ac = set(signalling_ac['Wormbase.ID'])
genes_qc = set(signalling_qc['Wormbase.ID'])
genes_dtc = set(signalling_dtc['Wormbase.ID'])
genes_con = set(signalling_con['Wormbase.ID'])
#%%
import matplotlib.pyplot as plt
from venn import venn
data = {
    "Anchor Cell (AC)": genes_ac,
    "QC": genes_qc,
    "DTC": genes_dtc,
    "Control": genes_con
}
plt.figure(figsize=(10, 10))
venn(data)
plt.title("Signaling Gene Overlap (4 Sets)")
plt.show()
#%%
common_all = genes_ac & genes_qc & genes_dtc & genes_con

# 2. Common across exactly TWO cell types (excluding those in all three)
common_ac_qc = (genes_ac & genes_qc) - common_all
common_ac_dtc = (genes_ac & genes_dtc) - common_all
common_qc_dtc = (genes_qc & genes_dtc) - common_all

# 3. Unique to ONE specific cell type
unique_ac = genes_ac - (genes_qc | genes_dtc | genes_con)
unique_qc = genes_qc - (genes_ac | genes_dtc | genes_con)
unique_dtc = genes_dtc - (genes_ac | genes_qc | genes_con)

#%%
signalling_common_all = signalling[signalling['Wormbase.ID'].isin(common_all)]


#%%
ecm_ac = ac[ac['Category.1'] == 'Extracellular material']
ecm_qc = qc[qc['Category.1'] == 'Extracellular material']
ecm_dtc = dtc[dtc['Category.1'] == 'Extracellular material']
ecm_con = con[con['Category.1'] == 'Extracellular material']
#%%
ecm = pd.concat([ecm_ac, ecm_qc, ecm_dtc, ecm_con], ignore_index=True)
ecm = ecm.drop_duplicates(subset=['Wormbase.ID'])
#%%
genes_ac = set(ecm_ac['Wormbase.ID'])
genes_qc = set(ecm_qc['Wormbase.ID'])
genes_dtc = set(ecm_dtc['Wormbase.ID'])
genes_con = set(ecm_con['Wormbase.ID'])
#%%
import matplotlib.pyplot as plt
from venn import venn
data = {
    "Anchor Cell (AC)": genes_ac,
    "QC": genes_qc,
    "DTC": genes_dtc,
    "Control": genes_con
}
plt.figure(figsize=(10, 10))
venn(data)
plt.title("Extracellular Material Gene Overlap (4 Sets)")
plt.show()

#%%
traf_ac = ac[ac['Category.1'] == 'Trafficking']
traf_qc = qc[qc['Category.1'] == 'Trafficking']
traf_dtc = dtc[dtc['Category.1'] == 'Trafficking']
traf_con = con[con['Category.1'] == 'Trafficking']

traf = pd.concat([traf_ac, traf_qc, traf_dtc, traf_con], ignore_index=True)
traf = traf.drop_duplicates(subset=['Wormbase.ID'])

genes_ac = set(traf_ac['Wormbase.ID'])
genes_qc = set(traf_qc['Wormbase.ID'])
genes_dtc = set(traf_dtc['Wormbase.ID'])
genes_con = set(traf_con['Wormbase.ID'])

import matplotlib.pyplot as plt
from venn import venn
data = {
    "Anchor Cell (AC)": genes_ac,
    "QC": genes_qc,
    "DTC": genes_dtc,
    "Control": genes_con
}
plt.figure(figsize=(10, 10))
venn(data)
plt.title("Trafficking Gene Overlap (4 Sets)")
plt.show()
































#%%
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# 1. Structure the extracted data
data = {
    'Category': ['Cytoskeleton', 'Signaling', 'Extracellular material', 'Trafficking'],
    'Control': [5, 7, 35, 4],
    'AC': [15, 41, 56, 12],
    'DTC': [38, 133, 34, 24], # Missing Trafficking data for DTC
    'QC': [12, 10, np.nan, np.nan],  # Missing Extracellular and Trafficking data for QC
    # 'total': [371, 1188, 495, 205]
}

df = pd.DataFrame(data)

# 2. Melt the DataFrame to make it compatible with Seaborn's grouped barplot
df_melted = df.melt(id_vars='Category', var_name='Condition', value_name='Count')

# 3. Set up the plotting style
sns.set_theme(style="whitegrid")
plt.figure(figsize=(10, 6))

# 4. Create the grouped bar chart
ax = sns.barplot(
    data=df_melted, 
    x='Category', 
    y='Count', 
    hue='Condition',
    palette="Set1" # You can change the color palette here
)

# 5. Customize the plot labels and title
plt.title('Counts by Functional Category and Condition', fontsize=16, pad=15)
plt.xlabel('Functional Category', fontsize=12)
plt.ylabel('Count', fontsize=12)

# Move the legend outside the plot area so it doesn't overlap the bars
plt.legend(title='Condition', bbox_to_anchor=(1.05, 1), loc='upper left')

# Adjust layout to prevent clipping and display the plot
plt.tight_layout()
plt.show()
