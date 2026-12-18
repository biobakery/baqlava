import pandas as pd
import os
import re

# this is done before / upstream of database generation workflow. 
# this makes the most sense to do manually in a jupyter notebook since new iterations of database reference files
# will likely have slightly different formatting than existing ones.


################### ICTV ######################

# ICTV taxonomy: 
ICTV = pd.read_csv("/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/reference_files/VMR_MSL38_v1.csv")

ICTV = ICTV[ICTV['Genome coverage']!='No entry in Genbank']

ICTV = ICTV.copy()
ICTV['Virus REFSEQ accession'] = ICTV['Virus REFSEQ accession'].fillna(ICTV['Virus GENBANK accession'])

#adjust four lines for bad parsing of segmented genomes
ICTV_formatted = ICTV.replace("L: MN567049; MN567050; S:MN567048", "L: MN567049; L2: MN567050; S: MN567048")
ICTV_formatted = ICTV_formatted.replace("LK928904 (2253.0260)","LK928904")
ICTV_formatted = ICTV_formatted.replace("NC_003197","NC_010463")

#NC_003197 was replaced with record Felsduovirus Fels2, NC_010463 since ICTV record was incorrect (salmonella genome)

def split_out_all_accessions(df):
    df1 = df.copy()
    segmented = df1[df1['Virus REFSEQ accession'].str.contains(':')]
    
    segmented2 = segmented.copy()
    segmented2['Virus REFSEQ accession'] = segmented2['Virus REFSEQ accession'].apply(lambda x: re.split(r'; |, |;',x))
    segmented3 = segmented2.explode('Virus REFSEQ accession')
    segmented3 = segmented3[segmented3['Virus REFSEQ accession']!='']
    segmented3[['segmented','Virus REFSEQ accession']] = segmented3['Virus REFSEQ accession'].str.split(': |:', 1, expand=True)

    remainders = df1[~df1['Virus REFSEQ accession'].str.contains(':')]
    
    incomplete = remainders[remainders['Virus REFSEQ accession'].str.contains(';|,')]
    incomplete2 = incomplete.copy()
    incomplete2['Virus REFSEQ accession'] = incomplete2['Virus REFSEQ accession'].apply(lambda x: re.split(r'; |, |;|,',x))
    incomplete3 = incomplete2.explode('Virus REFSEQ accession')
    incomplete3['segmented'] = 'incomplete_genome_fragments'
    
    remainders2 = remainders[~remainders['Virus REFSEQ accession'].str.contains(';|,')]
    return pd.concat([segmented3, incomplete3, remainders2])

ICTV_formatted2 = split_out_all_accessions(ICTV_formatted)

ICTV_tax = ICTV_formatted2[['Virus REFSEQ accession','Realm','Kingdom','Phylum','Class','Order','Family','Genus','Species']].drop_duplicates()

ICTV_fa = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/databases/ICTV.fa"

def get_ICTV_headers(file):
    headers = []
    accs = []
    with open(file, "r") as fa:
        for i in fa:
            i = i.strip()
            if len(i) == 0:
                pass
            elif i[0] == '>':
                headers.append(i[1:])
                accs.append(i.split(".")[0][1:])
            else:
                pass
    return pd.DataFrame({'Header':headers, 'Accession':accs})


ICTV_accs = get_ICTV_headers(ICTV_fa) 

ICTV_gb = "ictv_all.gb"

def get_ICTV_years(file):
    loci = []
    years = []
    counter = 0
    with open(file, "r") as gb:
        keep_loc = ""
        for i in gb:
            counter += 1
            i = i.strip()
            #if counter < 100:
            #    print(i)
            if 'LOCUS' in i:
                keep_loc = ""
                loc = i.split(" ")
                for j in loc:
                    if j == 'LOCUS' or j == '':
                        pass
                    else:
                        keep_loc = j
                        break
            elif 'JOURNAL' in i:
                if 'Unpublished' in i:
                    pass
                    #loci.append(keep_loc)
                    #years.append('unpub')
                else:
                    yrs = i.split(" ")
                    for k in yrs:
                        if "(" in k: 
                            if 'misc' in k or 'MDPI' in k or 'N.Y.' in k or 'Jpn.' in k:
                                pass
                            elif len(k) == 6 and k[-1] == ")": 
                                loci.append(keep_loc)
                                years.append(k[1:-1])
                                break
                            elif len(k) == 13:
                                loci.append(keep_loc)
                                years.append(k[8:-1])
                                break
                            else:
                                pass
                                
            else:
                pass
    retdf = pd.DataFrame({'Year':years, 'Accession':loci})
    retdf['Year'] = retdf['Year'].astype(int)
    retdf2 = retdf.groupby('Accession', as_index=False).min()
    return retdf2


ICTV_years = get_ICTV_years(ICTV_gb) 

def merge_ictv_info(tax_df, yrs_df, headers_df):
    df1 = headers_df.copy()
    df2 = tax_df.copy()
    df3 = pd.merge(df1, df2, left_on='Accession', right_on='Virus REFSEQ accession', how='inner')#checked to make sure no drop outs: how='outer', indicator=True).query("_merge=='right_only'")
    df4 = yrs_df.copy()
    df5 = pd.merge(df3, df4, on='Accession', how='left')
    df5['Database'] = 'ICTV'
    return df5[['Header', 'Realm', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Year', 'Accession', 'Database']]

final_ICTV = merge_ictv_info(ICTV_tax, ICTV_years, ICTV_accs)


################### putative taxonomies: ######################

MSL_ref = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/reference_files/VMR_MSL38_v1.csv"

crass_file = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/reference_files/CrAssphage_ref.csv"
crass_db = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/databases/CrAssphage.fasta"

GVD_file = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/reference_files/GVD_ref.txt"
GVD_db = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/databases/GVD_1.7.2018.fna"

ribo_file = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/reference_files/RiboV1_ref.tsv"
ribo_db = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/databases/RiboV1.4_Contigs.fasta"

ncbi_db = "/n/holystore01/LABS/huttenhower_lab/Users/jjensen/baqlavav02/v02_making_database/databases/RefSeq.fasta"


################### CrAssphage ######################

def crassphage_taxonomy(adddf, adddb):
    df1 = pd.read_csv(adddf)[['representative','Phylum','Class','Order','Family','Genus']]

    headers = []
    accs = []
    with open(adddb, "r") as fa:
        for i in fa:
            i = i.strip()
            if len(i) == 0:
                pass
            elif i[0] == '>':
                headers.append(i[1:])
                accs.append(i.split(" ")[0][1:])
            else:
                pass
    header_df = pd.DataFrame({'Header':headers, 'representative':accs})
    
    df2 = pd.merge(df1, header_df, on='representative', how='inner')
    
    # add in missing Realm & Kingdom information:
    df2_1 = df2.copy().query("Phylum=='Hofneiviricota'")
    df2_1['Realm'] = 'Monodnaviria'
    df2_1['Kingdom'] = 'Loebvirae'
    df2_2 = df2.copy().query("Phylum=='Phixviricota'")
    df2_2['Realm'] = 'Monodnaviria'
    df2_2['Kingdom'] = 'Sangervirae'
    df2_3 = df2.copy().query("Phylum=='Uroviricota'")
    df2_3['Realm'] = 'Duplodnaviria'
    df2_3['Kingdom'] = 'Heunggongvirae'
    
    df3 = pd.concat([df2_1, df2_2, df2_3]).rename(columns={'representative':'Accession'})
    df3['Database'] = 'CrAssphage'
    return df3[['Header', 'Realm', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Database', 'Accession']]
    
crass_tax = crassphage_taxonomy(crass_file, crass_db)

################### GVD ######################

def GVD_taxonomy(adddf, adddb, ictv_MSLlookup):
    df1 = pd.read_csv(adddf, sep='\t')[['Contig','Viral_Taxonomy']]
    df2 = pd.read_csv(ictv_MSLlookup)[['Realm','Kingdom','Phylum','Class','Order','Family']].drop_duplicates().dropna(subset=["Family"])
    df3 = pd.merge(df1, df2, left_on='Viral_Taxonomy', right_on='Family', how='left', indicator=True)
    
    df3_1 = df3.query("Viral_Taxonomy=='Siphoviridae'")
    df3_2 = df3.query("Viral_Taxonomy=='Podoviridae'")
    df3_3 = df3.query("Viral_Taxonomy=='Myoviridae'")
    df3_4 = pd.concat([df3_1, df3_2, df3_3])
    
    df3_4['Class'] = 'Caudoviricetes'
    df3_4['Phylum'] = 'Uroviricota'
    df3_4['Kingdom'] = 'Heunggongvirae'
    df3_4['Realm'] = 'Duplodnaviria'
    
    df4 = df3_4[['Contig','Realm','Kingdom','Phylum','Class']]
    
    df3_5 = df3.copy().query("Viral_Taxonomy=='Herpesviridae'")
    df3_5['Order'] = 'Herpesvirales'
    df3_5['Class'] = 'Herviviricetes'
    df3_5['Phylum'] = 'Peploviricota'
    df3_5['Kingdom'] = 'Heunggongvirae'
    df3_5['Realm'] = 'Duplodnaviria'
    
    df5 = df3_5[['Contig','Realm','Kingdom','Phylum','Class','Order']]
    
    df6 = df3.copy().query("Viral_Taxonomy!='Siphoviridae'").query("Viral_Taxonomy!='Podoviridae'").query("Viral_Taxonomy!='Myoviridae'").query("Viral_Taxonomy!='Herpesviridae'")
    df7 = pd.concat([df4, df5, df6])
    df7['Database'] = 'GVD'
    
    headers = []
    with open(adddb, "r") as fa:
        for i in fa:
            i = i.strip()
            if len(i) == 0:
                pass
            elif i[0] == '>':
                headers.append(i[1:])
            else:
                pass
    header_df = pd.DataFrame({'Header':headers})
    
    df8 = pd.merge(df7, header_df, left_on='Contig', right_on='Header', how='inner')
    df8['Database'] = 'GVD'
    return df8[['Header', 'Realm', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Database']]
    
GVD_tax = GVD_taxonomy(GVD_file, GVD_db, MSL_ref)

################### RiboV1 ######################

def ribo_taxonomy(adddf, adddb):
    df1 = pd.read_csv(adddf, sep="\t")[['ND','Full_name','Phylum','Class','Order','Family','Genus']]
    df1['Realm'] = 'Riboviria'
    df1['Kingdom'] = 'Orthornavirae'
    
    headers = []
    with open(adddb, "r") as fa:
        for i in fa:
            i = i.strip()
            if len(i) == 0:
                pass
            elif i[0] == '>':
                headers.append(i[1:])
            else:
                pass
    header_df = pd.DataFrame({'Header':headers})
    
    df2 = pd.merge(df1, header_df, left_on='ND', right_on='Header')
    df2['Database'] = 'Ribo'
    return df2[['Header', 'Realm', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Database']]

        
ribo_tax = ribo_taxonomy(ribo_file, ribo_db)

################### NCBI ######################

def ncbi_taxonomy_step1(adddb):
    headers = []
    accs = []
    with open(adddb, "r") as fa:
        for i in fa:
            i = i.strip()
            if len(i) == 0:
                pass
            elif i[0] == '>':
                headers.append(i[1:])
                accs.append(i.split(" ")[0][1:])
            else:
                pass
    header_df = pd.DataFrame({'Header':headers, 'Accession':accs})
    return header_df

def ncbi_taxonomy_step2(header_df, tax_df, MSL_lookup):
    df1 = pd.read_csv(tax_df, sep="\t")
    df2 = header_df.copy()
    df3 = pd.merge(df1, df2, left_on='Unnamed: 7', right_on='Accession', how='inner')
    df4 = pd.read_csv(MSL_lookup)[['Realm', 'Kingdom', 'Phylum']].drop_duplicates().dropna(subset=['Phylum'])
    df5 = pd.merge(df3, df4, left_on='phylum', right_on='Phylum', how='left')
    df5 = df5.rename(columns={'class':'Class','order':'Order','family':'Family','genus':'Genus','species':'Species'})
    df5['Database'] = 'RefSeq'
    return df5[['Header','Realm','Kingdom','Phylum','Class','Order','Family','Genus','Species', 'Accession', 'Database']]
    
    
ncbi1 = ncbi_taxonomy_step1(ncbi_db)    
##take output from step 1 and convert to taxonomy with taxonomizr with R
ncbi_tax = ncbi_taxonomy_step2(ncbi1, "taxonomizrz_accs_wtaxonomy.txt", MSL_ref)

################### combine all taxonomies: ######################

all_taxonomy = pd.concat([final_ICTV, crass_tax, GVD_tax, ribo_tax, ncbi_tax])

def format_and_bubble_down_taxonomy(tax_df):
    df1 = tax_df.copy()
    
    f_Realm = []
    f_Kingdom = []
    f_Phylum = []
    f_Class = []
    f_Order = []
    f_Family = []
    f_Genus = []
    
    counter = 0
    for i in range(len(df1)):
        counter += 1
        if counter % 10000 == 0:
            print(counter)
        last_known = "viruses"
        if str(df1.iloc[i]['Realm']) == 'nan' or str(df1.iloc[i]['Realm']) == 'Unclassified':
            f_Realm.append('viruses_unclassified')
        else:
            r = df1.iloc[i]['Realm'].lower()
            last_known = r
            f_Realm.append(r)
        
        if str(df1.iloc[i]['Kingdom']) == 'nan' or str(df1.iloc[i]['Kingdom']) == 'Unclassified':
            f_Kingdom.append(last_known + '_unclassified')
        else:
            k = df1.iloc[i]['Kingdom'].lower()
            last_known = k
            f_Kingdom.append(k)
            
        if str(df1.iloc[i]['Phylum']) == 'nan' or str(df1.iloc[i]['Phylum']) == 'Unclassified':
            f_Phylum.append(last_known + '_unclassified')
        else:
            p = df1.iloc[i]['Phylum'].lower()
            last_known = p
            f_Phylum.append(p)
            
        if str(df1.iloc[i]['Class']) == 'nan' or str(df1.iloc[i]['Class']) == 'Unclassified':
            f_Class.append(last_known + '_unclassified')
        else:
            c = df1.iloc[i]['Class'].lower()
            last_known = c
            f_Class.append(c)
            
        if str(df1.iloc[i]['Order']) == 'nan' or str(df1.iloc[i]['Order']) == 'Unclassified':
            f_Order.append(last_known + '_unclassified')
        elif df1.iloc[i]['Order'] == 'Caudovirales' or df1.iloc[i]['Order'] == 'caudovirales':
            last_known = 'caudoviricetes'
            f_Order.append('caudoviricetes_unclassified')
        else:
            o = df1.iloc[i]['Order'].lower()
            last_known = o
            f_Order.append(o)
            
        if str(df1.iloc[i]['Family']) == 'nan' or str(df1.iloc[i]['Family']) == 'Unclassified':
            f_Family.append(last_known + '_unclassified')
        else:
            f = df1.iloc[i]['Family'].lower()
            last_known = f
            f_Family.append(f)
            
        if str(df1.iloc[i]['Genus']) == 'nan' or str(df1.iloc[i]['Genus']) == 'Unclassified':
            f_Genus.append(last_known + '_unclassified')
        else:
            g = df1.iloc[i]['Genus'].lower()
            last_known = g
            f_Genus.append(g)
            
        #print(str(df1.iloc[i]['Realm']), str(df1.iloc[i]['Kingdom']), str(df1.iloc[i]['Phylum']), str(df1.iloc[i]['Class']), str(df1.iloc[i]['Order']), str(df1.iloc[i]['Family']), str(df1.iloc[i]['Genus']))
        #print(f_Realm[-1], f_Kingdom[-1], f_Phylum[-1], f_Class[-1], f_Order[-1], f_Family[-1], f_Genus[-1])
        #print("\n")
    
    df2 = df1.copy()
    df2['Realm'] = f_Realm
    df2['Kingdom'] = f_Kingdom
    df2['Phylum'] = f_Phylum
    df2['Class'] = f_Class
    df2['Order'] = f_Order
    df2['Family'] = f_Family
    df2['Genus'] = f_Genus
    return df2
            
        
all_taxonomy2 = format_and_bubble_down_taxonomy(all_taxonomy)
all_taxonomy2.to_csv("input/reference_files/BAQLaVa_genome_taxonomies_formatted.tsv", sep="\t")      

