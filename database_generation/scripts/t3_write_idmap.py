import pandas as pd
import sys

#sysargv1: ORFs/BAQLaVa_ORFs_clean.faa

def make_idmap(f1):
    names = []
    lens = []
    
    AA_length = ""
    with open(f1, "r") as fasta:
        for i in fasta:
            i = i.strip()
            #print(i)
            if len(i) == 0:
                pass
            elif i[0] == ">":
                lens.append(len(AA_length)*3)
                AA_length = ""
                names.append(i[1:])
            else:
                if "*" in i:
                    AA_length += i[:-1]
                else:
                    AA_length += i
    
    lens.append(len(AA_length))

    retdf = pd.DataFrame({'Name':names, 'Name2':names, 'Length':lens[1:]})
    return retdf

make_idmap(sys.argv[1]).to_csv(sys.argv[2], sep="\t", header=False, index=False)
