# AD 12/18/2025
import pandas as pd
import numpy as np
"""
this function takes in a propensity csv file according to 
our registered format and prints out a .txt file

"""
def av_iso_list(inp):
    """
    Takes input dataFrame and calcs propensity
    """
    output_df = []
    output_std = []
    output_var = []
    for i in range(len(inp)):
        output_df.append(inp.iloc[i,::].mean())
        output_std.append(inp.iloc[i,::].std())
        output_var.append(inp.iloc[i,::].var())
    return output_df,output_std,output_var

def print_out(input_csv_file_name,out_name:str=None):
    t_df = pd.read_csv(input_csv_file_name)
    out_mu,out_std,out_var = av_iso_list(t_df)
    if not out_name:
        out_name = f"{input_csv_file_name[:-4]}.txt"

    with open(out_name,"w+") as ww:
        ww.write("# particle ID | propensity (C_B) | stnd dev | variance\n")
        for ind,(t_mu,t_std,t_var) in enumerate(zip(out_mu,out_std,out_var)):
            ww.write(f"{ind}\t{t_mu:0.3f}\t{t_std:0.3f}\t{t_var:0.3f}\n")
