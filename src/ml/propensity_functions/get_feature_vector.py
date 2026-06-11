from propensity_functions import *
import argparse
from pathlib import Path
import glob
###
parser = argparse.ArgumentParser()
parser.add_argument("filename",type=str)
args = parser.parse_args()
##f"propensity_{Path(names[0]).stem}_tau_{tau}"
print("you kept track of your frames right? do you know the timestep?")
names = glob.glob(args.filename)
for name in names:
    print("# STARTING",name)
    get_gauss_kernel(name,frames=[0,100,10],name=f"features_{Path(name).stem}")
    print("# FINISHED")
print("getting features is,, completed\nYaaY")
