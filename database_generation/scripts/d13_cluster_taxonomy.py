import pandas as pd
import sys

#sysargv1 = reference_files/ICTV_ref2.txt
#sysargv2 = cluster/final_clusters.txt
#sysargv3 = final_databases/BAQLaVa_nucleotidedb_reference_file.txt
#sysargv4 = genome_taxonomy_formatted.tsv
###sysargv5 = idmap.txt

binomial_errors = pd.DataFrame({'n_observed_less_than_or_equal_to':[2,8,15,20,30,40,50,60,100,200,300,400,500,1000,2000,3000,4000], 'n_errors_permitted':[0,1,2,3,4,6,7,8,10,20,30,40,50,100,200,300,400]})

def new_format_reference_assign_taxonomy(clusters, ref1, ref2, biner):
    df1 = pd.read_csv(clusters, sep="\t", index_col="Unnamed: 0")
    df2 = pd.read_csv(ref1, sep="\t", index_col="Unnamed: 0")
    df3 = pd.read_csv(ref2, sep="\t", index_col="Unnamed: 0")
    df4 = pd.merge(df2, df3, left_on=['Orig_Header'], right_on=['Header'], how='left')[['Orig_Header', 'New_Header',
                                                                                                         'Realm', 'Kingdom','Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 
                                                                                                         'Year','Accession', 'Database']]
    df5 = pd.merge(df4, df1, left_on='New_Header', right_on='cluster_member', how='right').drop_duplicates()
    df6 = df5.copy()
    # account for a problematic ICTV genome that does not resolve at Realm 
    # remove this for new iterations of ICTV! But account for similar VGBs as necesssary by hand:
    df6 = df6[df6['New_Header'] != 'BAQ00025852']
    df6 = df6[df6['New_Header'] != 'BAQ00012129']
    
    #return df6
    # NOW WE WANT TO RECONCILE TAXONOMY FOR VGBS AND FORMAT THEM IN A UNIFIED WAY:
    
    VGB = []
    RECONCILED_TAXONOMY = []
    REFERENCE_TAXONOMY = []
    OTHER_ICTV_GENOMES = []
    DATABASE = []
    
    counter = 0
    for i in list(set(df6['VGB'])):
        counter += 1
        if counter % 500 == 0:
            print(counter/len(list(set(df6['VGB']))))
            #return pd.DataFrame({'VGB':VGB, 'Taxonomy':RECONCILED_TAXONOMY, 'Reference Species':REFERENCE_TAXONOMY, 'Other ICTV Genomes in VGB':OTHER_ICTV_GENOMES, 'Database':DATABASE})
        VGB.append(i)
        tempdf = df6.copy()[df6['VGB']==i]
        tempdf = tempdf.dropna(subset=['Realm'])
        if len(tempdf) == 0:
            RECONCILED_TAXONOMY.append("r__viruses_unclassified;k__viruses_unclassified;p__viruses_unclassified;c__viruses_unclassified;o__viruses_unclassified;f__viruses_unclassified;g__viruses_unclassified")
            REFERENCE_TAXONOMY.append(i)
            OTHER_ICTV_GENOMES.append('NA')
            DATABASE.append('NA')
        elif len(tempdf) == 1:
            if str(tempdf.iloc[0]['Realm']) == 'nan':
                # All genomes with known taxonomy were filled in at all taxonomic levels. 
                # If Realm (or another tax clade) is NA, then there is not a known taxonomy for it 
                RECONCILED_TAXONOMY.append('NA')
                REFERENCE_TAXONOMY.append(i)
                OTHER_ICTV_GENOMES.append('NA')
                DATABASE.append(tempdf.iloc[0]['Database'])
            elif tempdf.iloc[0]['Database'] == 'ICTV':
                RECONCILED_TAXONOMY.append("r__" + tempdf.iloc[0]['Realm'] + ";k__" + tempdf.iloc[0]['Kingdom'] + ";p__" + tempdf.iloc[0]['Phylum'] + ";c__" + tempdf.iloc[0]['Class'] + ";o__" + tempdf.iloc[0]['Order'] + ";f__" + tempdf.iloc[0]['Family'] + ";g__" + tempdf.iloc[0]['Genus'])
                REFERENCE_TAXONOMY.append(tempdf.iloc[0]['Species'])
                OTHER_ICTV_GENOMES.append(tempdf.iloc[0]['Species'])
                DATABASE.append('ICTV')
            else:
                RECONCILED_TAXONOMY.append("r__" + tempdf.iloc[0]['Realm'] + ";k__" + tempdf.iloc[0]['Kingdom'] + ";p__" + tempdf.iloc[0]['Phylum'] + ";c__" + tempdf.iloc[0]['Class'] + ";o__" + tempdf.iloc[0]['Order'] + ";f__" + tempdf.iloc[0]['Family'] + ";g__" + tempdf.iloc[0]['Genus'])
                REFERENCE_TAXONOMY.append(i)
                OTHER_ICTV_GENOMES.append('NA')
                DATABASE.append(tempdf.iloc[0]['Database'])
        else:
            if 'ICTV' in set(tempdf['Database']):
                tempdf2 = tempdf.query("Database=='ICTV'")
                rec = reconcile_taxonomy(tempdf2, biner)
                RECONCILED_TAXONOMY.append(rec[0])
                OTHER_ICTV_GENOMES.append(", ".join(list(set(tempdf2.dropna(subset=['Species'])['Species']))))
                tempdf3 = tempdf2.dropna(subset = ['Year'])
                tempdf3['Year'] = tempdf3['Year'].astype(int)
                try:
                    REFERENCE_TAXONOMY.append(tempdf3.sort_values(by='Year', ascending=True).iloc[0]['Species'])
                except:
                    REFERENCE_TAXONOMY.append(tempdf2.sort_values(by='Species', ascending=True).iloc[0]['Species'])
                DATABASE.append('ICTV')
            else:
                rec = reconcile_taxonomy(tempdf, biner)
                RECONCILED_TAXONOMY.append(rec[0])
                REFERENCE_TAXONOMY.append(i)
                OTHER_ICTV_GENOMES.append('NA')
                DATABASE.append(rec[1])

    
    return pd.DataFrame({'VGB':VGB, 'Taxonomy':RECONCILED_TAXONOMY, 'Reference Species':REFERENCE_TAXONOMY, 'Other ICTV Genomes in VGB':OTHER_ICTV_GENOMES, 'Database':DATABASE})

    
def reconcile_taxonomy(df, biner):
    if len(set(df['Genus'])) == 1:
        if 'ICTV' in list(df['Database']):
            return ["r__" + df.iloc[0]['Realm'] + ";k__" + df.iloc[0]['Kingdom'] + ";p__" + df.iloc[0]['Phylum'] + ";c__" + df.iloc[0]['Class'] + ";o__" + df.iloc[0]['Order'] + ";f__" + df.iloc[0]['Family'] + ";g__" + df.iloc[0]['Genus'], 'ICTV']        
        else:
            df2 = df.copy().dropna(subset=['Database'])
            if len(df2) >= 1:
                dat = df2.groupby('Database', as_index=False).count().sort_values(by='Genus', ascending=False).iloc[0]['Database']
            else:
                dat = 'NA'
            return ["r__" + df.iloc[0]['Realm'] + ";k__" + df.iloc[0]['Kingdom'] + ";p__" + df.iloc[0]['Phylum'] + ";c__" + df.iloc[0]['Class'] + ";o__" + df.iloc[0]['Order'] + ";f__" + df.iloc[0]['Family'] + ";g__" + df.iloc[0]['Genus'], dat]
    else:
        #print(df.iloc[0]['VGB'])
        #print('checking genus concordance')
        ret = eval_genus_concordance(df, biner)
        if ret == "no concordance":
            #print('no concordance at genus')
            ret = eval_family_concordance(df, biner)
            if ret == "no concordance":
                #print('no concordance at family')
                ret = eval_order_concordance(df, biner)
                if ret == "no concordance":
                    #print('no concordance')
                    ret = eval_class_concordance(df, biner)
                    if ret == "no concordance":
                        #print('no concordance')
                        ret = eval_phylum_concordance(df, biner)
                        if ret == "no concordance":
                            #print('no concordance')
                            ret = eval_kingdom_concordance(df, biner)
                            if ret == "no concordance":
                                ret = eval_realm_concordance(df, biner)
                                return ret
                                
                            else:
                                #print('concordant at kingdom after reconciling')
                                return ret
                        else:
                            #print('concordant at phylum after reconciling')
                            return ret
                    else:
                        #print('concordant at class after reconciling')
                        return ret
                else:
                    #print('concordant at order after reconciling')
                    return ret
            else:
                #print('concordant at family after reconciling')
                return ret
        else:
            #print('concordant at genus after reconciling')
            return ret
     
    
def eval_genus_concordance(df, biner):
    df1 = df.copy()
    df2 = df1.dropna(subset=['Genus'])
    df3 = df2.copy()[~df2['Genus'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all genera are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet genus assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Genus']).groupby('Genus', as_index=False).count().max()['Realm']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_genus = df4.dropna(subset=['Genus']).groupby('Genus', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Genus']
        df5 = df4[df4['Genus'] == concordant_genus]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Database']
        
        return ["r__" + df5.iloc[0]['Realm'] + ";k__" + df5.iloc[0]['Kingdom'] + ";p__" + df5.iloc[0]['Phylum'] + ";c__" + df5.iloc[0]['Class'] + ";o__" + df5.iloc[0]['Order'] + ";f__" + df5.iloc[0]['Family'] + ";g__" + df5.iloc[0]['Genus'], database]

    else:
        
        return "no concordance"
    

def eval_family_concordance(df, biner):
    #print(df.iloc[0]['VGB'])
    df1 = df.copy()
    df2 = df1.dropna(subset=['Family'])
    df3 = df2.copy()[~df2['Family'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all family are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet family assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Family']).groupby('Family', as_index=False).count().max()['Realm']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_family = df4.dropna(subset=['Family']).groupby('Family', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Family']
        df5 = df4[df4['Family'] == concordant_family]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Database']
        
        if 'unclassified'  in concordant_family:
            concordant_genus = concordant_family
        else:
            concordant_genus = concordant_family + "_unclassified"

        return ["r__" + df5.iloc[0]['Realm'] + ";k__" + df5.iloc[0]['Kingdom'] + ";p__" + df5.iloc[0]['Phylum'] + ";c__" + df5.iloc[0]['Class'] + ";o__" + df5.iloc[0]['Order'] + ";f__" + concordant_family + ";g__" + concordant_genus, database]

    else:
        return "no concordance"
    
def eval_order_concordance(df, biner):
    df1 = df.copy()
    df2 = df1.dropna(subset=['Order'])
    df3 = df2.copy()[~df2['Order'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all order are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet order assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Order']).groupby('Order', as_index=False).count().max()['Realm']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_order = df4.dropna(subset=['Order']).groupby('Order', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Order']
        df5 = df4[df4['Order'] == concordant_order]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Database']
        
        if 'unclassified'  in concordant_order:
            concordant_family = concordant_order
        else:
            concordant_family = concordant_order + "_unclassified"

        return ["r__" + df5.iloc[0]['Realm'] + ";k__" + df5.iloc[0]['Kingdom'] + ";p__" + df5.iloc[0]['Phylum'] + ";c__" + df5.iloc[0]['Class'] + ";o__" + concordant_order + ";f__" + concordant_family + ";g__" + concordant_family, database]

    else:
        return "no concordance"
    
    
def eval_class_concordance(df, biner):
    df1 = df.copy()
    df2 = df1.dropna(subset=['Class'])
    df3 = df2.copy()[~df2['Class'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all in class are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet class assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Class']).groupby('Class', as_index=False).count().max()['Realm']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_class = df4.dropna(subset=['Class']).groupby('Class', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Class']
        df5 = df4[df4['Class'] == concordant_class]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Database']
        
        if 'unclassified'  in concordant_class:
            concordant_order = concordant_class
        else:
            concordant_order = concordant_class + "_unclassified"

        return ["r__" + df5.iloc[0]['Realm'] + ";k__" + df5.iloc[0]['Kingdom'] + ";p__" + df5.iloc[0]['Phylum'] + ";c__" + concordant_class + ";o__" + concordant_order + ";f__" + concordant_order + ";g__" + concordant_order, database] 

    else:
        return "no concordance"
    
def eval_phylum_concordance(df, biner):
    df1 = df.copy()
    df2 = df1.dropna(subset=['Phylum'])
    df3 = df2.copy()[~df2['Phylum'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all in phylum are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet phylum assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Phylum']).groupby('Phylum', as_index=False).count().max()['Realm']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_phyl = df4.dropna(subset=['Phylum']).groupby('Phylum', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Phylum']
        df5 = df4[df4['Phylum'] == concordant_phyl]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Database']
        
        if 'unclassified'  in concordant_phyl:
            concordant_class = concordant_phyl
        else:
            concordant_class = concordant_phyl + "_unclassified"

        return ["r__" + df5.iloc[0]['Realm'] + ";k__" + df5.iloc[0]['Kingdom'] + ";p__" + concordant_phyl + ";c__" + concordant_class + ";o__" + concordant_class + ";f__" + concordant_class + ";g__" + concordant_class, database] 

    else:
        return "no concordance"
    
def eval_kingdom_concordance(df, biner):
    df1 = df.copy()
    df2 = df1.dropna(subset=['Kingdom'])
    df3 = df2.copy()[~df2['Kingdom'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all in kingdom are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet kingdom assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Kingdom']).groupby('Kingdom', as_index=False).count().max()['Realm']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_king = df4.dropna(subset=['Kingdom']).groupby('Kingdom', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Kingdom']
        df5 = df4[df4['Kingdom'] == concordant_king]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Realm', ascending=False).iloc[0]['Database']
        
        if 'unclassified'  in concordant_king:
            concordant_phyl = concordant_king
        else:
            concordant_phyl = concordant_king + "_unclassified"

        return ["r__" + df5.iloc[0]['Realm'] + ";k__" + concordant_king + ";p__" + concordant_phyl + ";c__" + concordant_phyl + ";o__" + concordant_phyl + ";f__" + concordant_phyl + ";g__" + concordant_phyl, database] 

    else:
        return "no concordance"
    

def eval_realm_concordance(df, biner):
    df1 = df.copy()
    df2 = df1.dropna(subset=['Realm'])
    df3 = df2.copy()[~df2['Realm'].str.contains('unclassified')]
    if len(df3) >= 1:
        # continue with df3
        df4 = df3.copy()
    else:
        # all in realm are 'clade_unclassified', continue with full df
        df4 = df2.copy()
    
    n_obs = len(df4)
    
    if n_obs == 0:
        return "no concordance"
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet realm assignment with binomial error model:
    n_genus_concord = df4.dropna(subset=['Realm']).groupby('Realm', as_index=False).count().max()['Kingdom']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_realm = df4.dropna(subset=['Realm']).groupby('Realm', as_index=False).count().sort_values(by='Kingdom', ascending=False).iloc[0]['Realm']
        df5 = df4[df4['Realm'] == concordant_realm]
        database = df5.groupby('Database', as_index=False).count().sort_values(by='Kingdom', ascending=False).iloc[0]['Database']
        
        if 'unclassified'  in concordant_realm:
            concordant_king = concordant_realm
        else:
            concordant_king = concordant_realm + "_unclassified"

        return ["r__" + concordant_realm + ";k__" + concordant_king + ";p__" + concordant_king + ";c__" + concordant_king + ";o__" + concordant_king + ";f__" + concordant_king + ";g__" + concordant_king, database] 

    else:
        return ["r__viruses_unclassified;k__viruses_unclassified;p__viruses_unclassified;c__viruses_unclassified;o__viruses_unclassified;f__viruses_unclassified;g__viruses_unclassified" , 'NA']
    
    
def assign_segmentation(f1, baqref, clusref):
    df1 = pd.read_csv(f1, sep="\t", index_col='Unnamed: 0')
    df2 = df1.dropna(subset=['segmented'])
    df3 = df2.groupby(['Species', 'segmented'], as_index=False).first().groupby(['Species'], as_index=False).count().query("segmented>1")
    df4 = df3[['Species']].reset_index()
    
    df4['sg'] = df4['index'] + 1
    df4['sg'] = df4['sg'].astype(str)
    df4['segment_group'] = 'segment_group_' + df4['sg']
    df5 = df4[['Species','segment_group']]

    df6 = pd.merge(df5, df1, on=['Species'], how='outer')
    
    df7 = pd.read_csv(baqref, sep="\t").query("database=='ICTV'")[['Orig_Header', 'New_Header']]
    df8 = pd.merge(df6, df7, left_on='header', right_on='Orig_Header', how='outer', indicator=True).dropna(subset=['segment_group'])
    
    df9 = pd.read_csv(clusref, sep="\t")[['VGB','cluster_member']].drop_duplicates()
    df10 = pd.merge(df8, df9, left_on='New_Header', right_on='cluster_member')
    
    return df10[['VGB','segment_group','Realm','Kingdom','Phylum','Class','Order','Family','Genus','Species']].drop_duplicates()

def reconcile_segment_groups(df, biner):
    df1 = df.copy()
    VGBs_in_morethan1_sg = list(set(df1['VGB']))##list(df1.groupby('VGB', as_index=False).count().query("segment_group>1")['VGB'])
    
    working_lis = VGBs_in_morethan1_sg.copy()
    working_df = df1.copy()
    retdf = pd.DataFrame({})
    
    for i in VGBs_in_morethan1_sg:
        if i in working_lis:
          
            #print("working on ", i)
            tempdf1 = working_df.copy()[df1['VGB']==i][['segment_group']].drop_duplicates()
            tempdf2 = pd.merge(working_df.copy(), tempdf1, on='segment_group', how='inner')[['VGB']].drop_duplicates()
            tempdf3 = pd.merge(working_df.copy(), tempdf2, on='VGB', how='inner')[['segment_group']].drop_duplicates()
            tempdf4 = pd.merge(working_df.copy(), tempdf3, on='segment_group', how='inner')[['VGB']].drop_duplicates()
            tempdf5 = pd.merge(working_df.copy(), tempdf4, on='VGB', how='inner')[['segment_group']].drop_duplicates()
            tempdf6 = pd.merge(working_df.copy(), tempdf5, on='segment_group', how='inner')[['VGB']].drop_duplicates()
            tempdf7 = pd.merge(working_df.copy(), tempdf6, on='VGB', how='inner')[['segment_group']].drop_duplicates()
            tempdf8 = pd.merge(working_df.copy(), tempdf7, on='segment_group', how='inner')[['VGB']].drop_duplicates()
            tempdf9 = pd.merge(working_df.copy(), tempdf8, on='VGB', how='inner')
            if len(tempdf7) != len(tempdf9[['segment_group']].drop_duplicates()):
                print('segment group added, keep coding')
        
            species_con = eval_species_concordance_seg(tempdf9, biner)
            if species_con == 'no concordance':
                genus_con = eval_genus_concordance_seg(tempdf9, biner)
                if genus_con == 'no concordance':
                    print('no genus concordance - keep coding')
                else:
                    #print('reconciles at genus')
                    metadat = genus_con
            else:
                #print('reconciles at species')
                metadat = species_con
            
            tempdf10 = tempdf9.copy()[['segment_group']].drop_duplicates()
            tempdf10['new_segment_group'] = tempdf9.iloc[0]['segment_group']
            tempdf10['Taxonomy'] = metadat[0]
            tempdf10['Reference Species'] = metadat[1]
            tempdf10['Other ICTV Genomes in VGB'] = metadat[2]
            retdf = pd.concat([retdf, tempdf10])
            for j in tempdf9['VGB']:
                working_df = working_df[working_df['VGB']!=j]
                try:
                    working_lis.remove(j)
                except:
                    pass
        else:
            pass
    
    df11 = pd.merge(df1.copy(), retdf, on='segment_group', how='right')[['VGB','segment_group','new_segment_group', 'Taxonomy','Reference Species', 'Other ICTV Genomes in VGB']]
    df11['Database'] = 'ICTV'
    
    return df11


def eval_species_concordance_seg(df, biner):
    df1 = df.copy()
    df2 = df1[['VGB', 'Species']].drop_duplicates()
    
    n_obs = len(df2)
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet genus assignment with binomial error model:
    n_species_concord = df2.groupby('Species', as_index=False).count().max()['VGB']
    n_genus_err = n_obs - n_species_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_species = df2.groupby('Species', as_index=False).count().sort_values(by='VGB', ascending=False).iloc[0]['Species']
        df3 = df1[df1['Species'] == concordant_species][:1]
        
        return [format_tax(df3), concordant_species, concordant_species]

    else:
        
        return "no concordance"    
    

def eval_genus_concordance_seg(df, biner):
    df1 = df.copy()
    df2 = df1[['VGB', 'Genus']].drop_duplicates()
    
    n_obs = len(df2)
    
    for j in range(len(biner)):
        if biner.iloc[j]['n_observed_less_than_or_equal_to'] >= n_obs:
            n_err_allowed = biner.iloc[j]['n_errors_permitted']
            #print(n_obs, 'genomes observed, ', n_err_allowed, 'errors allowed to call taxonomy')
            break
    
    # check to see if genus can meet genus assignment with binomial error model:
    n_genus_concord = df2.groupby('Genus', as_index=False).count().max()['VGB']
    n_genus_err = n_obs - n_genus_concord
    if int(n_genus_err) <= int(n_err_allowed):
        
        concordant_genus = df2.groupby('Genus', as_index=False).count().sort_values(by='VGB', ascending=False).iloc[0]['Genus']
        df3 = df1[df1['Genus'] == concordant_genus]
        rep_info = get_rep_species(df1)
        
        return [format_tax(df3), rep_info[0], rep_info[1]] #["r__" + df3.iloc[0]['Realm'] + ";k__" + df3.iloc[0]['Kingdom'] + ";p__" + df3.iloc[0]['Phylum'] + ";c__" + df3.iloc[0]['Class'] + ";o__" + df3.iloc[0]['Order'] + ";f__" + df3.iloc[0]['Family'] + ";g__" + df3.iloc[0]['Genus'], concordant_genus + '_unclassified']

    else:
        
        return "no concordance" 
    
    
def format_tax(df):
    df1 = df.copy()
    tax = ""
    last_known = "viruses_unclassified"
    if str(df1.iloc[0]['Realm']) == 'nan':
        tax += "r__" + last_known + ";"
    else:
        last_known = df1.iloc[0]['Realm']
        tax += "r__" + df1.iloc[0]['Realm'] + ";"
    
    if str(df1.iloc[0]['Kingdom']) == 'nan':
        if 'unclassified' in last_known:
            tax += "k__" + last_known + ";"
        else:
            tax += "k__" + last_known + "_unclassified;"
    else:
        last_known = df1.iloc[0]['Kingdom']
        tax += "k__" + df1.iloc[0]['Kingdom'] + ";"
        
    if str(df1.iloc[0]['Phylum']) == 'nan':
        if 'unclassified' in last_known:
            tax += "p__" + last_known + ";"
        else:
            tax += "p__" + last_known + "_unclassified;"
    else:
        last_known = df1.iloc[0]['Phylum']
        tax += "p__" + df1.iloc[0]['Phylum'] + ";"
    
    if str(df1.iloc[0]['Class']) == 'nan':
        if 'unclassified' in last_known:
            tax += "c__" + last_known + ";"
        else:
            tax += "c__" + last_known + "_unclassified;"
    else:
        last_known = df1.iloc[0]['Class']
        tax += "c__" + df1.iloc[0]['Class'] + ";"
        
    if str(df1.iloc[0]['Order']) == 'nan':
        if 'unclassified' in last_known:
            tax += "o__" + last_known + ";"
        else:
            tax += "o__" + last_known + "_unclassified;"
    else:
        last_known = df1.iloc[0]['Order']
        tax += "o__" + df1.iloc[0]['Order'] + ";"
        
    if str(df1.iloc[0]['Family']) == 'nan':
        if 'unclassified' in last_known:
            tax += "f__" + last_known + ";"
        else:
            tax += "f__" + last_known + "_unclassified;"
    else:
        last_known = df1.iloc[0]['Family']
        tax += "f__" + df1.iloc[0]['Family'] + ";"
        
    if str(df1.iloc[0]['Genus']) == 'nan':
        if 'unclassified' in last_known:
            tax += "g__" + last_known + ";"
        else:
            tax += "g__" + last_known + "_unclassified;"
    else:
        last_known = df1.iloc[0]['Genus']
        tax += "g__" + df1.iloc[0]['Genus'] + ";"
        
    return tax
    
def get_rep_species(df):
    df1 = df.copy()[['VGB','Species']]
    all_ICTV = ", ".join(list(set(df1['Species'])))
    rep = df1.groupby("Species", as_index=False).count().sort_values(by='VGB', ascending=False).iloc[0]['Species']
    return [rep, all_ICTV]
    
def segments_step2(i2):
    df1 = i2.copy()
    segms = list(set(df1['new_segment_group']))
    retdf = pd.DataFrame({})
    
    for i in segms:
        tempdf = df1.copy()[df1['new_segment_group']==i]
        n_segms = len(set(tempdf['segment_group']))
        if n_segms == 1:
            tempdf['conserved_VGB'] = 'conserved'
            retdf = pd.concat([retdf, tempdf])
        else:
            tempdf2 = tempdf.copy()[['VGB','segment_group']].drop_duplicates().groupby('VGB', as_index=False).count()
            tempdf3 = tempdf2.copy()[tempdf2['segment_group']==n_segms]
            tempdf3['conserved_VGB'] = 'conserved'
            retdf = pd.concat([retdf, tempdf])

    df2 = pd.merge(df1, retdf[['VGB','conserved_VGB']].drop_duplicates(), on='VGB', how='outer')
    df2['conserved_VGB'] = df2['conserved_VGB'].fillna('not_conserved')
    df3 = df2[['VGB','new_segment_group','Taxonomy','Reference Species','conserved_VGB', 'Other ICTV Genomes in VGB','Database']].drop_duplicates().rename(columns={'new_segment_group':'segment_group'})
    return df3

def final_reconciliation_step(fulldf, segmdf):
    df1 = fulldf.copy()
    df2 = fulldf[['VGB']].drop_duplicates()
    df3 = segmdf.copy()
    df4 = df3[['VGB']].drop_duplicates()
    df5 = pd.merge(df2, df4, on='VGB', how='outer', indicator=True).query("_merge=='left_only'")
    df6 = pd.merge(df5, df1, on='VGB', how='left')
    df7 = pd.concat([df6, df3])
    df8 = df7[['VGB', 'Taxonomy', 'Reference Species', 'Other ICTV Genomes in VGB', 'Database', 'segment_group', 'conserved_VGB']].drop_duplicates()
    df8['segment_group'] = df8['segment_group'].fillna(df8['VGB'])
    return df8

def combine_VGB_genomes_markers_for_ref(taxformat, clusters, idmap):
    df1 = taxformat.copy()
    df2 = pd.read_csv(clusters, sep="\t", index_col='Unnamed: 0')[['VGB','cluster_member']].drop_duplicates()
    
    df3 = pd.read_csv(idmap, sep="\t", names=['id1', 'id2', 'marker_len'])
    genom = []
    for i in range(len(df3)):
        genom.append(df3.iloc[i]['id1'].split("_")[0])
    df3['cluster_member'] = genom
    
    df4 = pd.merge(df2, df3, on='cluster_member', how='outer')[['VGB','cluster_member','id1','marker_len']].rename(columns={'cluster_member':'genome', 'id1':'marker'})
    df5 = pd.merge(df1, df4, on='VGB', how='outer', indicator=True)
    return df5

def combine_VGB_genomes_markers_for_ref(taxformat, clusters, idmap):
    df1 = taxformat.copy()
    df2 = pd.read_csv(clusters, sep="\t", index_col='Unnamed: 0')[['VGB','cluster_member']].drop_duplicates()
    
    df3 = pd.read_csv(idmap, sep="\t", names=['id1', 'id2', 'marker_len'])
    genom = []
    for i in range(len(df3)):
        genom.append(df3.iloc[i]['id1'].split("_")[0])
    df3['cluster_member'] = genom
    
    df4 = pd.merge(df2, df3, on='cluster_member', how='outer')[['VGB','cluster_member','id1','marker_len']].rename(columns={'cluster_member':'genome', 'id1':'marker'})
    df5 = pd.merge(df1, df4, on='VGB', how='outer', indicator=True)
    df5['marker'] =  df5['marker'].fillna('no_marker')
    return df5

taxonomy_formatted = new_format_reference_assign_taxonomy(sys.argv[2], sys.argv[3], sys.argv[4], binomial_errors)
taxonomy_formatted['Other ICTV Genomes in VGB'] = taxonomy_formatted['Other ICTV Genomes in VGB'].fillna('NA')

ictv1 = assign_segmentation(sys.argv[1], sys.argv[3], sys.argv[2])
ictv2 = reconcile_segment_groups(ictv1, binomial_errors)
ictv3 = segments_step2(ictv2)

VGB_taxonomy = final_reconciliation_step(taxonomy_formatted, ictv3)
VGB_taxonomy.to_csv(sys.argv[5], sep="\t")

#marker_taxonomy = combine_VGB_genomes_markers_for_ref(VGB_taxonomy, sys.argv[2], sys.argv[5])
#marker_taxonomy.to_csv(sys.argv[7], sep="\t")
