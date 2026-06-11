# AD 11/11/2025
from propensity_functions import *
import MDAnalysis as md
import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis.transformations import NoJump
import pandas as pd
import glob
import argparse
from datetime import datetime
import getpass
from pathlib import Path
import scienceplots
plt.style.use('science')

#####
"""
this reads a directory containing ICE trajectories, then
gets the propensity for each one, and then uh, takes
the variance of that propensity, which is the \\chi parameter
they all talk about
"""
###
parser = argparse.ArgumentParser()
parser.add_argument("file_dir",help="path to directory containing your trajectories\n!WARNING!\nwill use all in the *dcd in dir")
#parser.add_argument("tau",help="lagtime to look at")
args = parser.parse_args()
#####
names = glob.glob(f"{args.file_dir}*dcd")[:30]
#print(args.tau)
tmp = md.Universe(names[0])
out = []
taus = []
## propensity , (output_propensity_std,output_propensity_var)
for t in range(1,len(tmp.trajectory)):
    prop,[std,var] = get_propensity(names=names,tau=int(t))
    out.append(3277*np.array(prop[:3277]).var())
    taus.append(t)

fig,axs = plt.subplots()

#axs.plot(std,label="std")
#axs.plot(var,label="$\\chi^2$")
axs.plot(taus,out)
plt.show()

with open(f"CB_data{Path(names[0]).stem}.txt","w") as cb_out:
    cb_out.write(f"# Data for bond-breaking correlation\n# written by:{getpass.getuser()} at {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} AD\n#\n")
    cb_out.write("# tau/frames\t\\chi_4\n")
    for (step,val) in zip(taus,out):
        cb_out.write(f"{step:0.3f}\t{val:0.3f}\n")
