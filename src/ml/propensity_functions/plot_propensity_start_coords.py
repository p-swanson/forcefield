from plot_propensity import *
import argparse
import matplotlib.pyplot as plt
import MDAnalysis as md
import pandas as pd
##
parser = argparse.ArgumentParser()
parser.add_argument("start_coords")
parser.add_argument("propensity",help="csv file of propensities, see get_propensity funct")
args = parser.parse_args()
####
df = pd.read_csv(args.propensity)
#
u = md.Universe(args.start_coords,topology_format="LAMMPSDUMP")
plot_prop(df,u.atoms,0.5,10)

