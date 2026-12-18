import os
import pandas as pd
import sys


def format_ORFs_get_info(file_i, file_o):
    name = []
    header = []
    with open(file_i, "r") as faa:
        with open(file_o, "w") as out:
            for i in faa:
                i = i.strip()
                if i[0] == '>':
                    name.append(i.split(" ")[0][1:] + "_ORF")
                    header.append(i[1:])
                    out.write(i.split(" ")[0] + "_ORF")
                    out.write("\n")
                else:
                    out.write(i)
                    out.write("\n")
    return pd.DataFrame({'name':name,'full_header_info':header})
            
        

name_faa = os.path.split( sys.argv[1] )[0] + "/BAQLaVa_ORFs_clean.faa"
name_df = os.path.split( sys.argv[1] )[0] + "/BAQLaVa_ORFs_names.tsv"

df1 = format_ORFs_get_info(sys.argv[1], name_faa)
df1.to_csv(name_df, sep="\t")
