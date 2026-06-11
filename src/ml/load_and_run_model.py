# AD 11/12/2025 ICXC NIKA
import torch
import datetime
import getpass
import pathlib
#from custom_dataset import *
import numpy as np
#import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from scipy.stats import pearsonr
#from propensity_functions import *
#import matplotlib as mpl
#import time
from tae import *
#from utils import *
#import MDAnalysis as md
import argparse
from propensity_functions import *
#import scienceplots
import glob
#import os
#plt.style.use('science')
"""
this bad boy loads up a fresh .pt 
file, which you probably forgot if
it was the correct one anyway haha
..
then it tests against your desired uh
feature input file. for the entirety of 
the frames in the file (you do know your frame
save timestep right?) then saves a fig 
of the results and uhh, also a text 
file because i bet youll want to 
change the plot layout
====================================
	   CHANGELOG
====================================
* AD 2/1/2026: cleaned up a bit, and made print mesages uniform

"""
####### PARAMS ###########
parser = argparse.ArgumentParser()
parser.add_argument("pt",help=".pt file you want to load up",type=str)
parser.add_argument("feature_vectors",help="feature (matrix) vector(s) in .npy format can also be directory",type=str)
parser.add_argument("propensities",help="file .csv (or directory) of the propensities to test against",type=str)
args = parser.parse_args()
#
debug = False
#########################
dbmsg = "# [ LOAD AND RUN ]:"
#########################
#
mod = time_lagged_autoencoder(input_dim=200, latent_dim=2, hidden_dim=1000)
# 
print(f"{dbmsg} LOADING MODEL")
mod = torch.load(args.pt,weights_only=False)
mod.eval()
#
print(f"{dbmsg} MODEL LOADED")
print(f"{dbmsg} STARTING")
# 
to_use_features = glob.glob(args.feature_vectors)
sorted_features = sorted(to_use_features,key=lambda y : float(y.split("_")[-2]))

working_dir = os.path.dirname(os.path.realpath(to_use_features[0]))
print(f"{dbmsg} USING FEATURE VECTOR DIR: {working_dir} WITH {len(sorted_features)} FILES")
# now create a list of all of the propensity files
# these files are from the ICE at the specified lagtime

to_use_propensities = glob.glob(args.propensities)
working_dir = os.path.dirname(os.path.realpath(to_use_propensities[0]))
sorted_prop = sorted(to_use_propensities,key=lambda w : float(w.split("_")[-1].split(".")[0]))[::2]
print(f"{dbmsg} USING PROPENSITY DIR: {working_dir} WITH {len(sorted_prop)} FILES")
#
rho_out = [] # to hold pearsons
tau_out = [] # to hold the tau from the propensity files
#

if debug:
	print("length of propensities")
	for names in sorted_prop:
		print(names)

	print("length of features")
	for names in sorted_features:
		print(names)

#print("length of features",len(sorted_features))
# okay
# now, for each propensity
ll = [i for i in range(50)]
for ind_1,(prop_to_test,tru_tau) in enumerate(zip(sorted_prop,ll)):
	lambda_1 = pd.DataFrame() # start a dater
	lambda_2 = pd.DataFrame() # need a second one
	t_tau = int(prop_to_test.split("_")[-1].split(".")[0])
	tau_out.append(t_tau) # get time
	# then, for each feature to test (derived from all of the ICE)
	for ind_2,to_use in enumerate(to_use_features):
		# load the features
		#t_feature = np.load(to_use)
		t_feature = 2*np.load(to_use)
		#to_fit = torch.from_numpy(t_feature[int(t_tau-1)//10][:3277]) 
		to_fit = torch.from_numpy(t_feature[tru_tau][:3277]) 
		# at the same time as the propensity evaluated
		out = mod.transform(to_fit) # see what mr TAE has to say
		#print("fitteded dator",t_tau-1)
		# send the results to a dataframe
		lambda_1[f"{ind_2}"] = pd.Series(out[:,0])
		lambda_2[f"{ind_2}"] = pd.Series(out[:,1])
	# then, when we're done for a trial, take PCA of the data for each particle
	pca_1 = []
	#print(lambda_1)
	print(f"{dbmsg} TAU {t_tau} COMPLETE, PROCEEDING WITH PCA")
	#print("the uh, we uh, i forgot")
	#print("oh yeah, length of lambda =",len(lambda_1))
	for part in range(len(lambda_1)):
		# now, get lambda one and two for each particle 
		lambda_p1 = np.array(lambda_1.iloc[part][1:])
		lambda_p2 = np.array(lambda_2.iloc[part][1:])
		#print("lmbda_1",len(lambda_p1))
		#print("lmbda_2",len(lambda_p2))
		# combine
		t_lambda = np.vstack([lambda_p1,lambda_p2])
		t_dimensions = t_lambda.shape #this is dumB
		#t_lambda = np.array([lambda_p1,lambda_p2]).reshape(30,2)
		t_lambda = t_lambda.reshape(t_dimensions[::-1])
		# prime up some PCA
		pca = PCA(n_components=2)
		proj = pca.fit_transform(t_lambda)
		pca_1.append(proj[0])
	pca_1 = np.array(pca_1)
	# now pca_1 contains the PC for each particle
	df = pd.read_csv(prop_to_test) # read the propensity csv
	true_prop = np.array(av_iso_list(df)) # take the ensemble average
	true_prop = true_prop[:3277] # just select A particles
	# now test pearsonR
	#print(pca_1[:,0])
	rho = pearsonr(true_prop,pca_1[:,0])#[0]
	rho_out.append(rho[0])
	print(f"{dbmsg} COMPARISON OF TAU",t_tau,"COMPLETED, CONTINUE")
################# WRITE OUT ###############################

with open("test_all.txt","w") as r:
	r.write(f"# WRITTEN BY: {getpass.getuser()} AD ICXC\n")
	r.write(f"# ON: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')} AD\n#\n")
	r.write("# this file contains the pearson correlation coeff\n")
	r.write("# for KA mixture tested against the propensities\n")
	r.write("# tau\tpearsonr\n")
	for (vals,taus) in zip(rho_out,tau_out):
		r.write(f"{taus:0.3f}\t{vals:0.3f}\n")
