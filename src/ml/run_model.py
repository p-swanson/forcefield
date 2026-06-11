# AD 12/09/2025
# fixed to run on starling
# created AD 11/11/205
import torch
import datetime
#from custom_dataset import *
from old_custom_dataset import *
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from scipy.stats import pearsonr
from propensity_functions import *
import matplotlib as mpl
import time
from tae import *
from utils import *
#import MDAnalysis as md
import argparse
#import scienceplots
import glob
#plt.style.use('science')
"""
this bad boy runs the TAE then calls your dad
it uses the "custom dataloader" so all you need 
to input is your desired lagtime.
it will plot the results vs true propensity
then uh. save a .pt file of the model..
============================================
		CHANGELOG
============================================
* 1/30/26 AD: pruned and trimed the code so 
it doesnt look like trash and is somewhat 
understandable... added debug printing
* 2/2/2026 AD.. oh man, its feb... added naming feature
"""
def traj2transitionpair(traj, lagtime=50):
    """
    Transform the time-sequence trajectory into the transition pairs with given lagtime
    Parameters
    ----------
    traj: list-like, shape: (num_trajs, )(length_traj, num_features)
        The ensemble of trajectories used to create time lagged dataset.
    lagtime: int, default=None
        The lag time to construct the transition pairs, default unit is the frame
    ----------
    """
    try:
        len(traj.shape) == 3
    except:
        ValueError("The input data should have 3 dimensions;")
    
    _pastdata = []
    _futuredata = []
    for i in range(len(traj)):
        for j in range(len(traj[i])-lagtime):
            _pastdata.append(traj[i][j])
            _futuredata.append(traj[i][j+lagtime])
    return torch.from_numpy(np.array(_pastdata)), torch.from_numpy(np.array(_futuredata))
####### PARAMS ###########
parser = argparse.ArgumentParser()
parser.add_argument("name",help="model name",type=str)
parser.add_argument("bsize",help="model batch size",type=int)
parser.add_argument("lag",help="lagtime haha",type=int)
args = parser.parse_args()
#########################
print(f"# [ RUN MODEL ]: INIT SUCCESSUL")
#########################
# 	PARAMS		#
#########################
batch_size = args.bsize
to_test = "../../KA/testing_data/t50/features_KA_ICE_continue_28_t0.5.npy" 		# path to feature vector (.npy) to test
to_compare = "../../KA/propensities/propensity_KA_ICE_continue_18_t0.5_tau_10.csv" 	# path to the uh, propensite (.csv) you wish to compare

x = str(datetime.datetime.now())
y = x.split()
z = y[0].split("-")

trial_name = f"in_mem_dataset_{batch_size}_{"".join(z)}_v{args.name}"
n_epochs = 30 										# number of epochs dude...
#lag = 5
print(f"# [ RUN MODEL ]: USING LAGTIME OF: {args.lag}")
print(f"# [ RUN MODEL ]: USING TRIAL NAME OF: {trial_name}")
######################### NOW: 
files = glob.glob("../../KA/training_data/t50/*npy")
         
#########################
#t_data = custom_dataset(file_directory="../../KA/training_data/t50/",lagtime=args.lag)
#
dataset = DataLoader(t_data,shuffle=False,batch_size=batch_size)
print(f"# [ RUN MODEL ]: DATALOADER SET :)")
print(f"# [ RUN MODEL ]: USING BATCH SIZE OF {batch_size}")
mod = time_lagged_autoencoder(input_dim=200, latent_dim=2, hidden_dim=1000)
start = time.time()
print(f"# [ RUN MODEL ]: STARTING TRAINING")
mod.fit(dataset,print_log=False,num_epochs=n_epochs)
#err = mod.fit(dataset,print_log=False,num_epochs=30)
t = time.time()
print(f"# [ RUN MODEL ]: MODEL TRAINED, TOOK {t-start} SECONDS")
#torch.save(mod.state_dict(),f"KA_model_lagtime_{args.lag}.pt")
torch.save(mod,f"{trial_name}_KA_lag_{args.lag}.pt")
print(f"# [ RUN MODEL ]: SAVED MODEL AS {trial_name}_KA_model_lagtime_{args.lag}.pt")
print(f"# [ RUN MODEL ]: TESTING WITH FEATURE: {to_test}")
to_test = np.load(to_test)
#rando_ensemble_t44_0_2_100_every_5
#random_ensemble_t50_0_to_1k_every_10
# C/B = 1/2 = to_test[10] = 100\tau
to_fit = torch.from_numpy(to_test[10][:3277])
print(f"# [ RUN MODEL ]: LENGTH: {len(to_fit)}")
out = mod.transform(to_fit)
print(f"# [ RUN MODEL ]: DATA FIT")
###
print(f"# [ RUN MODEL ]: COMPARING TO PROPENSITY: {to_compare}")
df = pd.read_csv(to_compare)#[:3277] <- idk man
true_prop = np.array(av_iso_list(df)) #[:3277]
true_prop = true_prop[:3277]
#
fig,axs = plt.subplots(1,2,figsize=(6,3))
col = 'bwr'
cm = plt.cm.get_cmap(col)
z_c = true_prop #[:3277]
cmap = mpl.cm.bwr #coolwarm
#norm = mpl.colors.Normalize(vmin=min(propensity), vmax=max(propensity))
#cmap = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
cmap = mpl.cm.ScalarMappable(cmap=cmap) # no normalize
siz = 20

#ax.scatter(x,y,z,c=z_c,cmap=col,depthshade=dep,edgecolor='black',linewidth=0.25,s=siz)

cbar = plt.colorbar(cmap,ax=axs[1],label=r'Dynamic propensity / $\left\langle\frac{n(t|0)}{n_{\delta t}}\right\rangle_{ic}$')

axs[0].scatter(out[:,0],out[:,1],c=z_c,cmap=col,edgecolor='black',linewidth=0.25,s=siz)
axs[0].set_ylabel("$\\lambda_2$")
axs[0].set_xlabel("$\\lambda_1$")
axs[0].set_title("Non Orthoganalized")

pca = PCA(n_components=2)
proj = pca.fit_transform(out)

axs[1].scatter(proj[:,0],proj[:,1],c=z_c,cmap=col,edgecolor='black',linewidth=0.25,s=siz)
#axs[1].set_ylabel("$\\lambda_2$")
axs[1].set_xlabel("$\\lambda_1$")
axs[1].set_title("Orthoganalized")
fig.tight_layout()
fig.savefig(f"results_ortho_non_lagtime_{args.lag}.png")
#### compare
final = time.time()
t_time = final - start
print("# [ RUN MODEL ]: SANITY CHECK: LAMBDA SIZE:",out[:,0].shape)
#print("")
# dont look at this
x = str(datetime.datetime.now())
y = x.split()
z = y[0].split("-")
#
with open(f"{trial_name}_results_t50_lagtime_{args.lag}_{"".join(z)}.txt","w") as ww:
    ww.write(f"# FILE CREATED BY idk lol\n# AT {datetime.datetime.now()} AD\n")
    ww.write(f"# ======== TOTAL TIME: {t_time} ========")
    ww.write(f"\n# PEARSON-R\n# PCA {pearsonr(proj[:,0],true_prop)}")
    ww.write(f"\n# LAMBDA {pearsonr(out[:,0],true_prop)}")
    ww.write("\n# LAMBDA_1 LAMBDA_2 TRUE\n")
    for (lam,re) in zip(out,true_prop):
        ww.write(f"{lam[0]:0.6f}\t{lam[1]:0.6f}\t{re:0.6f}\n")


print(f"======== TOTAL TIME: {t_time} ======== ")
print("PEARSON-R\nPCA\n",pearsonr(proj[:,0],true_prop))
print("Lambda\n",pearsonr(out[:,0],true_prop))
