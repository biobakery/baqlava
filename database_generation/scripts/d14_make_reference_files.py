import pandas as pd
import sys


#sysargv1: marker_information/VGB_taxonomy.txt
#sysargv2: cluster/final_clusters.txt
#sysargv3: marker_information/idmap_nucleotide.txt
#sysargv4: marker_information/idmap_nucleotide.txt
#sysargv5: marker_information/nucleotide_marker_reference.txt (saved out)
#sysargv6: marker_information/translated_protein_reference.txt (saved out)

VGB_taxonomy_df = pd.read_csv(sys.argv[1], sep="\t", index_col='Unnamed: 0', low_memory=False)
final_clusters_df = pd.read_csv(sys.argv[2], sep="\t", index_col='Unnamed: 0', low_memory=False)
idmap_nucleotide = pd.read_csv(sys.argv[3], sep="\t", names = ['marker','marker2','len'])
idmap_protein = pd.read_csv(sys.argv[4], sep="\t", names = ['protein','protein2','len'])

def format_nuc_markers(df):
    df1 = df.copy()
    cluslis = []
    for i in df1['marker']:
        cluslis.append(i.split("_")[0])
    df1['cluster_member'] = cluslis
    return df1

def format_trans_proteins(df):
    df1 = df.copy()
    cluslis = []
    for i in df1['protein']:
        cluslis.append(i.split("_")[0])
    df1['cluster_member'] = cluslis
    return df1

def make_ref_files(sys1, sys2, sys3, sys4):
    df1 = pd.merge(sys1.copy(), sys2.copy()[['VGB', 'cluster_member']].drop_duplicates(), on='VGB', how='left')
    
    df2 = format_nuc_markers(sys3.copy())
    nucref = pd.merge(df1.copy(), df2[['marker','cluster_member','len']].drop_duplicates(), on='cluster_member', how='right')
    
    df3 = format_trans_proteins(sys4.copy())
    transref = pd.merge(df1.copy(), df3[['protein','cluster_member','len']].drop_duplicates(), on='cluster_member', how='right')
    
    return nucref, transref

a,b = make_ref_files(VGB_taxonomy_df, final_clusters_df, idmap_nucleotide, idmap_protein)
a.to_csv(sys.argv[5], sep="\t")
b.to_csv(sys.argv[6], sep="\t")
