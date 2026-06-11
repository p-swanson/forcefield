# AD 2/17/2026 ICXC NIKA
import time
import numpy
import torch
from torch.utils.data import Dataset, DataLoader
from tae import *
from utils import *
import glob
from in_memory_dataset import *
from pre_whitened_dataloader import *
from scipy.stats import pearsonr
from propensity_functions import *
import datetime
import matplotlib.pyplot as plt
#####
"""
this file runs the TAE at a given lag time, using IN MEMORY DATASET... 
might alloc idk, idc...
"""
to_test = "../../KA/testing_data/t50/features_KA_ICE_continue_26_t0.5.npy" # path to feature vector (.npy) to test
to_compare = "../../KA/propensities/t50/propensity_KA_ICE_continue_18_t0.5_tau_10.csv" # path to the uh, propensite (.csv) you wish to compare
BATCH = 64
EPOCH = 30
LR = 3e-4
########### GET NAME
x = str(datetime.datetime.now())
y = x.split()
z = y[0].split("-")
trial_name = f"in_mem_b_{BATCH}_e_{EPOCH}_lr_{LR}_lag_1_{"".join(z)}_v1"
#############
#data = in_mem_dataset("../../KA/training_data/features_from_ensemble_20frames_01tau/*.npy")
#dataset = data.build(batch_size=BATCH,indices=[0,3277,1],whiten=True) 
#dataset = zip(data.get_lag(debug=True))
### 
ttime="/mnt/f/glass_proj/KA/training_data/whitened/features_time_t.npy"
ttautime="/mnt/f/glass_proj/KA/training_data/whitened/features_time_tau.npy"
t_data = custom_dataset(time_t_file=ttime,time_ttau_file=ttautime,file_size=6881700)#lagtime=args.lag)
#
dataset = DataLoader(t_data,batch_size=BATCH,shuffle=False)
print("# [ RUN ]: BUILT DATASET")
mod = time_lagged_autoencoder(input_dim=200, latent_dim=2, hidden_dim=1000,learning_rate=LR)
start = time.time()
err = mod.fit(dataset,num_epochs=EPOCH)
end = time.time()
torch.save(mod,f"{trial_name}.pt")
print(f"# [ RUN ]: SAVED MODEL AS {trial_name}.pt")
print(f"# [ RUN ]: TESTING WITH FEATURE: {to_test}")
# C/B = 1/2 = to_test[10] = 100\tau
to_test = np.load(to_test)
to_fit = torch.from_numpy(to_test[10][:3277])
print(f"# [ RUN ]: LENGTH: {len(to_fit)}")
out = mod.transform(to_fit)
print(f"# [ RUN ]: DATA FIT")
###
print(f"# [ RUN ]: COMPARING TO PROPENSITY: {to_compare}")
df = pd.read_csv(to_compare)#[:3277] <- idk man
true_prop = np.array(av_iso_list(df)) #[:3277]
true_prop = true_prop[:3277]
t_time = end-start
print("# [ RUN ]: DONE")
with open(f"{trial_name}_results_t50_lagtime_1_{"".join(z)}.txt","w") as ww:
    ww.write(f"# FILE CREATED BY idk lol\n# AT {datetime.datetime.now()} AD\n")
    ww.write(f"# BATCH: {BATCH} EPOCH: {EPOCH} LR: {LR}\n")
    ww.write(f"# ======== TOTAL TIME: {t_time} ========")
    #ww.write(f"\n# PEARSON-R\n# PCA {pearsonr(proj[:,0],true_prop)}")
    ww.write(f"\n# LAMBDA {pearsonr(out[:,0],true_prop)}")
    ww.write("\n# LAMBDA_1 LAMBDA_2 TRUE\n")
    for (lam,re) in zip(out,true_prop):
        ww.write(f"{lam[0]:0.6f}\t{lam[1]:0.6f}\t{re:0.6f}\n")


print(f"======== TOTAL TIME: {t_time} ======== ")
#print("PEARSON-R\nPCA\n",pearsonr(proj[:,0],true_prop))
print("Lambda\n",pearsonr(out[:,0],true_prop))

#################################################
#                   PLOTTING                    #
#################################################

fig,axs = plt.subplots(figsize=(6,3))
axs.plot(err)
axs.set_ylabel("Error / MSE")
axs.set_xlabel("epoch")
plt.show()
