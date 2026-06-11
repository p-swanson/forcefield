# AD 11/11/2025
from propensity_functions import *
#import MDAnalysis as md
import numpy as np
#import matplotlib.pyplot as plt
#from MDAnalysis.transformations import NoJump
import pandas as pd
import glob
import argparse
from datetime import datetime
import getpass
from pathlib import Path
#import scienceplots
#plt.style.use('science')

#####
"""
This reads a directory containing csv files of propensities
reads the csv files (assuming they are all for a single time)
then takes the average C_B and its stdev and writes out to 
a text file.
then it emails you a pdf containing your address and geolocation
and sells all of your online data to the highest bidder
"""
###
parser = argparse.ArgumentParser()
parser.add_argument("file_dir",help="path to directory containing your propensities\n!WARNING!\nwill use all .csv in the dir")
#parser.add_argument("tau",help="lagtime to look at")
args = parser.parse_args()
#####
names = glob.glob(f"{args.file_dir}*.csv")#[:30]
# now, sort these mfs
sorted_props = sorted(names,key=lambda x: float(x.split("_")[-1].split(".")[0]))
# now uh, read these foos
tau_out = []
cb_out = []
cb_std = []
for prop in sorted_props:
    # get tau from the name of the file
    t_tau = int(prop.split("_")[-1].split(".")[0])
    tau_out.append(t_tau)
    #
    df = pd.read_csv(prop) # read the propensity csv
    true_prop = np.array(av_iso_list(df)) # take the ensemble average
    true_prop = true_prop[:3277] # just select A particles
    #
    cb_out.append(true_prop.mean())
    cb_std.append(true_prop.std())
## WRITE OUT
with open(f"CB_mean_w_time_t05.txt","w+") as tg:
    tg.write(f"# Data for bond-breaking correlation\n# written by:{getpass.getuser()} at {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} AD\n#\n")
    tg.write("# tau/frames\t<C_B>\tstdev(C_B)\n")
    for (step,val,stdev) in zip(tau_out,cb_out,cb_std):
        tg.write(f"{step:0.3f}\t{val:0.3f}\t{stdev:0.3f}\n")
