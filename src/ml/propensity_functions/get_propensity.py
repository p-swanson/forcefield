
from propensity_functions import *
import MDAnalysis as md
import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis.transformations import NoJump
import pandas as pd
import glob
import argparse
#####
parser = argparse.ArgumentParser()
parser.add_argument("file_dir",help="path to directory containing your trajectories\n!WARNING!\nwill use all in the dir")
parser.add_argument("tau",help="lagtime to look at")
args = parser.parse_args()
#####
names = glob.glob(f"{args.file_dir}*dcd")[:30]
#print(args.tau)

##
get_propensity(names=names,tau=int(args.tau))




